# Partículas 3D na GPU Metal (etapa 2): a atualização das partículas (T, P, taxa de deformação, deformação, viscosidade
# e o movimento de Euler) e a soma das partículas na malha (particles_to_mesh3!), cada processo MPI com as suas
# partículas. Liga-se com -metal_particles; os ganchos PARTICLE_UPDATE_HOOK e PARTICLE_MESH_HOOK do src/ chamam estas
# funções, e um caso que elas não cobrem volta ao código da CPU (a função devolve nothing ou false).
#
# Precisão: a GPU do M4 não tem Float64. Nas contas de cada partícula isso não pesa: as coordenadas vão em Float32
# (0,1 m num domínio de 1600 km, para achar o elemento e os pesos), as velocidades vão escaladas para não cair em
# números subnormais, e a viscosidade é calculada em logaritmo (exp(Q/nRT) passa de 1e38). O que se acumula passo a
# passo fica em Float64 na CPU: a posição (x += dt*u), a deformação (ε += dt*ε̇). Erro relativo esperado: ~1e-6 na
# viscosidade, ~1e-7 nas somas na malha (com atômicos, a ordem das somas muda de uma rodada para outra).
#
# Cobre: malha uniforme, sem periodic_boundary, sem magmatismo, sem strain_healing, Euler, rheology_model 0, 9 ou 19.

using KernelAbstractions, Metal
const KA = KernelAbstractions
const MJ = Mandyocjll
const LP = MJ.LibPETSc
const PP = MJ.P

mutable struct GPUParticles
    backend::Any
    cap::Int
    coor::Any; layer::Any; strain::Any; visc::Any; rate::Any     # entrada: coor = (rx, ry, rz, z) Float32; cell em layer
    vel::Any; e2::Any; lvisc::Any                                # saída da atualização
    V::Any; T::Any; Pn::Any                                      # campos locais (com ghosts) do processo
    sums::Any                                                    # 8 somas na malha (Float32)
    lay::Any                                                     # propriedades das camadas
    t_update::Float64; t_mesh::Float64; n_update::Int; n_mesh::Int
end
GPUParticles(backend) = GPUParticles(backend, 0, ntuple(_ -> nothing, 13)..., 0.0, 0.0, 0, 0)
const GP = Ref{GPUParticles}()

dev(be, T, n...) = KA.allocate(be, T, n...)

function ensure_capacity!(g::GPUParticles, n)
    n <= g.cap && return
    cap = max(n + n ÷ 8, 1024); be = g.backend
    g.coor = dev(be, Float32, 4, cap); g.layer = dev(be, Int32, 4, cap); g.strain = dev(be, Float32, cap)
    g.visc = dev(be, Float32, cap); g.rate = dev(be, Float32, cap)
    g.vel = dev(be, Float32, 3, cap); g.e2 = dev(be, Float32, cap); g.lvisc = dev(be, Float32, cap)
    g.cap = cap
end
ensure_field!(g, name, be, T, dims) = (a = getfield(g, name); (a === nothing || size(a) != dims) && setfield!(g, name, dev(be, T, dims...)); getfield(g, name))
# vista da CPU sobre um buffer da GPU (memória unificada do Metal; na CPU é o próprio array)
host(a::MtlArray) = unsafe_wrap(Array, a)
host(a::Array) = a

supported(m) = !m.periodic_boundary && MJ.uniform_mesh(m) && !m.use_magmatism && !m.use_strain_healing &&
    (m.rheology_model == 0 || (m.rheology_model in (9, 19) && m.use_nonlinear_method))

# ---- propriedades por camada, em Float64 na CPU, levadas a Float32 já nas formas que o núcleo usa ----------------
# colunas: vf, a1 = -log(A)/n, b1 = (1-n)/n, Q/(nR), V/(nR), c0max, c0min, mumax, mumin, rho, H, kappa, n
const NLP = 13
function layer_table(m, l)
    R = 8.3144
    nl = length(l.layer_density)
    t = zeros(Float32, NLP, nl)
    for q in 1:nl
        A, n, Q, V = l.layer_pre_exponential_factor[q], l.layer_power_law_exponent[q], l.layer_activation_energy[q], l.layer_activation_volume[q]
        t[:, q] .= (l.layer_viscosity_factor[q], A > 0 ? -log(A) / n : 0.0, (1 - n) / n, Q / (n * R), V / (n * R),
            l.layer_cohesion_max[q], l.layer_cohesion_min[q], l.layer_friction_angle_max[q], l.layer_friction_angle_min[q],
            l.layer_density[q], l.layer_radiogenic_heat[q], l.layer_thermal_conductivity[q], n)
    end
    return t
end

# ---- núcleo da atualização ---------------------------------------------------------------------------------------
@inline function log_viscosity(pr, lay, q, Tp, Pp, z, rate, strain)
    T = Float32
    vf = lay[1, q]
    rate = max(rate, T(1e-36))
    depth = pr.use_p ? zero(T) : max(-(z + pr.air), zero(T))
    P = pr.cpress >= 0 ? pr.cpress : max(Pp, zero(T))
    Pe = pr.use_p ? P : T(33000) * depth
    TK = Tp + T(273)
    L = if pr.model == 0
        pr.lref
    else                                                  # 9 e 19: creep de deslocamento (19: limitado pelo de difusão)
        Pc = pr.model == 9 ? Pe : P
        x = lay[2, q] + lay[3, q] * log(rate) + (lay[4, q] + lay[5, q] * Pc) / TK
        if pr.model == 19 && T(2.99) < lay[13, q] < T(3.01)
            x = min(x, pr.l19 + (T(240000) + T(5e-6) * P) / (T(8.3144) * TK))
        end
        x
    end
    pr.use_vf && (L += log(vf))
    if pr.plastic
        s = strain
        c0 = s < pr.wmin ? lay[6, q] : s > pr.wmax ? lay[7, q] : lay[6, q] - (lay[6, q] - lay[7, q]) * (s - pr.wmin) / (pr.wmax - pr.wmin)
        mu = s < pr.wmin ? lay[8, q] : s > pr.wmax ? lay[9, q] : lay[8, q] - (lay[8, q] - lay[9, q]) * (s - pr.wmin) / (pr.wmax - pr.wmin)
        L = min(L, log(c0 * cos(mu) + sin(mu) * Pe) - log(2 * rate))
    end
    L = clamp(L, pr.lmin, pr.lmax)
    return pr.g1 * (L - pr.lmin)                           # visc = computed_min * exp(isto)
end

@kernel function update3!(vel, e2o, lvo, @Const(coor), @Const(layer), @Const(strain), @Const(V), @Const(Tn), @Const(Pn),
                          @Const(lay), pr, dt, move)
    p = @index(Global, Linear)
    T = Float32
    if p <= pr.np
        @inbounds begin
            i, j, k = layer[1, p], layer[2, p], layer[3, p]; rx, ry, rz, z = coor[1, p], coor[2, p], coor[3, p], coor[4, p]
            a = i - pr.gx + Int32(1); b = j - pr.gy + Int32(1); c = k - pr.gz + Int32(1)       # malha térmica
            av = i - pr.vx + Int32(1); bv = j - pr.vy + Int32(1); cv = k - pr.vz + Int32(1)   # da_advection
            kx = 2rx - 1; ky = 2ry - 1; kz = 2rz - 1
            Tp = zero(T); Pp = zero(T); u1 = zero(T); u2 = zero(T); u3 = zero(T)
            e1 = zero(T); e2_ = zero(T); e3 = zero(T); e4 = zero(T); e5 = zero(T); e6 = zero(T)
            r1 = V[1, av, bv, cv]; r2 = V[2, av, bv, cv]; r3 = V[3, av, bv, cv]
            for ez in 0:1, ey in 0:1, ex in 0:1
                w = (ex == 1 ? rx : 1 - rx) * (ey == 1 ? ry : 1 - ry) * (ez == 1 ? rz : 1 - rz)
                sx = T(2ex - 1); sy = T(2ey - 1); sz = T(2ez - 1)
                Nx = sx * (1 + sy * ky) * (1 + sz * kz) / 4 / pr.dx
                Ny = (1 + sx * kx) * sy * (1 + sz * kz) / 4 / pr.dy
                Nz = (1 + sx * kx) * (1 + sy * ky) * sz / 4 / pr.dz
                ii = a + ex; jj = b + ey; kk = c + ez
                Tp += w * Tn[ii, jj, kk]; Pp += w * Pn[ii, jj, kk]
                iv = av + ex; jv = bv + ey; kv = cv + ez
                v1 = V[1, iv, jv, kv]; v2 = V[2, iv, jv, kv]; v3 = V[3, iv, jv, kv]
                u1 += w * v1; u2 += w * v2; u3 += w * v3
                # gradiente com a velocidade do primeiro nó subtraída (Σ N' = 0): evita o cancelamento em Float32
                d1 = v1 - r1; d2 = v2 - r2; d3 = v3 - r3
                e1 += Nx * d1; e2_ += Ny * d2; e3 += Nz * d3
                e4 += Ny * d1 + Nx * d2; e5 += Nz * d2 + Ny * d3; e6 += Nx * d3 + Nz * d1
            end
            mean = (e1 + e2_ + e3) / 3
            es = sqrt(((e1 - mean)^2 + (e2_ - mean)^2 + (e3 - mean)^2 + (e4^2 + e5^2 + e6^2) / 2) / 2)   # escalada
            rate = es / pr.vscale
            e2o[p] = es
            if move != 0
                vel[1, p] = u1; vel[2, p] = u2; vel[3, p] = u3
            end
            q = layer[4, p] + Int32(1)
            lvo[p] = log_viscosity(pr, lay, q, Tp, Pp * pr.pscale, z, rate, strain[p] + T(dt) * rate)
        end
    end
end

"Arrays locais (com ghosts) de um DMDA 3D, como Float32 (escalados) num buffer da GPU."
function upload_local!(g, name, be, da, vec, dof, scale)
    gx, gy, gz, gm, gn, gp = Int.(LP.DMDAGetGhostCorners(PP, da))
    dims = dof == 1 ? (gm, gn, gp) : (dof, gm, gn, gp)
    d = ensure_field!(g, name, be, Float32, dims)
    MJ.PETSc.with_local_array!(vec; write = false) do a
        h = host(d)
        Threads.@threads for q in eachindex(a); @inbounds h[q] = Float32(scale * a[q]); end
    end
    return d, (gx, gy, gz)
end

function sync(be)
    KA.synchronize(be)
end

function gpu_update_particles3!(m, range, layers, swarm, da_advection, local_velocity, da_Thermal, local_temperature,
    local_pressure, dt; move = false, runge_kutta_4 = nothing, shallowest = MJ.no_melt(m))
    supported(m) && runge_kutta_4 === nothing || return nothing
    g = GP[]; be = g.backend
    t0 = time()
    n = Int(LP.DMSwarmGetLocalSize(PP, swarm))
    ensure_capacity!(g, n)
    g.lay === nothing && (g.lay = (d = dev(be, Float32, NLP, length(layers.layer_density)); copyto!(d, layer_table(m, layers)); d))
    # escalas: velocidade (para a taxa de deformação não cair em subnormais) e pressão
    vmax = MJ.PETSc.with_local_array!(a -> maximum(abs, a; init = 0.0), local_velocity; write = false)
    vmax = MPI.Allreduce(vmax, max, MPI.COMM_WORLD)
    vscale = vmax > 0 ? 1 / vmax : 1.0
    pmax = MJ.PETSc.with_local_array!(a -> maximum(abs, a; init = 0.0), local_pressure; write = false)
    pmax = MPI.Allreduce(pmax, max, MPI.COMM_WORLD)
    pscale = pmax > 0 ? pmax : 1.0
    V, gv = upload_local!(g, :V, be, da_advection, local_velocity, 3, vscale)
    Tn, (gx, gy, gz) = upload_local!(g, :T, be, da_Thermal, local_temperature, 1, 1.0)
    Pn, _ = upload_local!(g, :Pn, be, da_Thermal, local_pressure, 1, 1 / pscale)
    hc, hl, hs = host(g.coor), host(g.layer), host(g.strain)
    MJ.with_field(swarm, MJ.PIC_COORDINATES, Float64) do coor
        MJ.with_field(swarm, "layer", MJ.PInt) do layer
        MJ.with_field(swarm, "strain_fac", Float64) do strain
            Threads.@threads for p in 1:n
                @inbounds begin
                    i, j, k, rx, ry, rz, z = MJ.locate3(m, coor[3p-2], coor[3p-1], coor[3p])   # em Float64, como na CPU
                    hc[1, p] = rx; hc[2, p] = ry; hc[3, p] = rz; hc[4, p] = z
                    hl[1, p] = i; hl[2, p] = j; hl[3, p] = k; hl[4, p] = layer[p]
                    hs[p] = strain[p]
                end
            end
        end end
    end
    pr = merge(params(m, range, n, gx, gy, gz, vscale, pscale), (vx = Int32(gv[1]), vy = Int32(gv[2]), vz = Int32(gv[3])))
    n > 0 && update3!(be, 256)(g.vel, g.e2, g.lvisc, g.coor, g.layer, g.strain, V, Tn, Pn, g.lay, pr, Float32(dt), Int32(move);
        ndrange = n)
    sync(be)
    hv, he, hlv = host(g.vel), host(g.e2), host(g.lvisc)
    cmin = range.computed_min_viscosity; iv = 1 / vscale
    MJ.with_field(swarm, MJ.PIC_COORDINATES, Float64) do coor
    MJ.with_field(swarm, "geoq_fac", Float64) do viscosity
    MJ.with_field(swarm, "strain_fac", Float64) do strain
    MJ.with_field(swarm, "strain_rate_fac", Float64) do strain_rate
        Threads.@threads for p in 1:n
            @inbounds begin
                e2 = iv * Float64(he[p])
                strain[p] += dt * e2; strain_rate[p] = e2
                viscosity[p] = cmin * exp(Float64(hlv[p]))
                if move
                    coor[3p-2] += dt * iv * hv[1, p]; coor[3p-1] += dt * iv * hv[2, p]; coor[3p] += dt * iv * hv[3, p]
                end
            end
        end
    end end end end
    move && LP.DMSwarmMigrate(PP, swarm, LP.PETSC_TRUE)
    g.n_update += 1; g.n_update > 1 && (g.t_update += time() - t0)
    return shallowest                 # sem magmatismo (supported) nenhuma partícula funde: a posição não muda
end

function params(m, range, n, gx, gy, gz, vscale, pscale)
    F = Float32
    lmin, lmax = log(m.min_viscosity), log(m.max_viscosity)
    f1 = log(range.computed_max_viscosity / range.computed_min_viscosity)
    return (np = Int32(n), Nx = Int32(m.Nx), Ny = Int32(m.Ny), Nz = Int32(m.Nz), gx = Int32(gx), gy = Int32(gy), gz = Int32(gz),
        dx = F(MJ.element_size_x(m)), dy = F(MJ.element_size_y(m)), dz = F(MJ.element_size_z(m)),
        Lx = F(m.Lx), Ly = F(m.Ly), depth = F(m.domain_depth), eb = F(m.boundary_offset),
        vscale = F(vscale), pscale = F(pscale), use_p = m.use_pressure_in_rheology, air = F(m.air_layer_thickness),
        cpress = F(m.constant_rheology_pressure), model = Int32(m.rheology_model), lref = F(log(m.reference_viscosity)),
        use_vf = m.use_viscosity_factor, plastic = m.use_nonlinear_method && m.use_plasticity,
        wmin = F(m.weakening_min), wmax = F(m.weakening_max), lmin = F(lmin), lmax = F(lmax), g1 = F(f1 / (lmax - lmin)),
        l19 = F(log(5656854249492380.0 / 66250.0)), harmonic = m.use_viscosity_harmonic_mean, shear = m.use_shear_heating, shs = F(m.shear_heating_scale_factor))
end

# ---- partículas -> malha ----------------------------------------------------------------------------------------
# somas: 1 rho, 2 H, 3 taxa, 4 peso, 5 viscosidade (elemento), 6 kappa (elemento), 7 contagem (elemento), 8 deformação
@kernel function to_mesh3!(S, @Const(coor), @Const(layer), @Const(visc), @Const(rate), @Const(strain), @Const(lay), pr, vs)
    p = @index(Global, Linear)
    T = Float32
    if p <= pr.np
        @inbounds begin
            i, j, k = layer[1, p], layer[2, p], layer[3, p]; rx, ry, rz = coor[1, p], coor[2, p], coor[3, p]
            a = i - pr.gx + Int32(1); b = j - pr.gy + Int32(1); c = k - pr.gz + Int32(1)
            q = layer[4, p] + Int32(1)
            rho = lay[10, q]; h = lay[11, q]; r = rate[p]
            pr.shear && (h += pr.shs * 4 * (visc[p] * vs) * r^2 / rho)   # visc em unidades de 1/vs
            sp = strain[p]
            for ez in 0:1, ey in 0:1, ex in 0:1
                w = (ex == 1 ? rx : 1 - rx) * (ey == 1 ? ry : 1 - ry) * (ez == 1 ? rz : 1 - rz)
                ii = a + ex; jj = b + ey; kk = c + ez
                KA.@atomic S[1, ii, jj, kk] += w * rho
                KA.@atomic S[2, ii, jj, kk] += w * h
                KA.@atomic S[3, ii, jj, kk] += w * r
                KA.@atomic S[4, ii, jj, kk] += w
                KA.@atomic S[8, ii, jj, kk] += w * sp
            end
            kap = lay[12, q]
            KA.@atomic S[5, a, b, c] += pr.harmonic ? 1 / visc[p] : visc[p]
            KA.@atomic S[6, a, b, c] += pr.harmonic ? 1 / kap : kap
            KA.@atomic S[7, a, b, c] += one(T)
        end
    end
end
@kernel function zero!(a); q = @index(Global, Linear); @inbounds a[q] = 0; end

const SUM_OF = (1, 2, 3, 4, 5, 6, 7, 8)        # L[q] <- S[q]; L[9:11] (magmatismo) ficam zero

function gpu_particles_to_mesh3!(m, layers, swarm, da_Thermal, L)
    supported(m) || return false
    g = GP[]; be = g.backend
    t0 = time()
    n = Int(LP.DMSwarmGetLocalSize(PP, swarm))
    ensure_capacity!(g, n)
    g.lay === nothing && (g.lay = (d = dev(be, Float32, NLP, length(layers.layer_density)); copyto!(d, layer_table(m, layers)); d))
    gx, gy, gz, gm, gn, gp = Int.(LP.DMDAGetGhostCorners(PP, da_Thermal))
    S = ensure_field!(g, :sums, be, Float32, (8, gm, gn, gp))
    zero!(be, 256)(S; ndrange = length(S))
    # viscosidade: escalada pela mínima em uso (a média harmônica soma 1/η, ~1e-25, ainda normal em Float32)
    vs = m.min_viscosity
    hc, hl, hs, hv, hr = host(g.coor), host(g.layer), host(g.strain), host(g.visc), host(g.rate)
    rs = Ref(0.0)
    MJ.with_field(swarm, MJ.PIC_COORDINATES, Float64) do coor
    MJ.with_field(swarm, "layer", MJ.PInt) do layer
    MJ.with_field(swarm, "geoq_fac", Float64) do visc
    MJ.with_field(swarm, "strain_rate_fac", Float64) do rate
    MJ.with_field(swarm, "strain_fac", Float64) do strain
        rmax = n == 0 ? 0.0 : maximum(abs, rate)
        rs[] = MPI.Allreduce(rmax, max, MPI.COMM_WORLD); rs[] = rs[] > 0 ? rs[] : 1.0
        ir = 1 / rs[]; iv = 1 / vs
        Threads.@threads for p in 1:n
            @inbounds begin
                i, j, k, rx, ry, rz, z = MJ.locate3(m, coor[3p-2], coor[3p-1], coor[3p])   # em Float64, como na CPU
                hc[1, p] = rx; hc[2, p] = ry; hc[3, p] = rz; hc[4, p] = z
                hl[1, p] = i; hl[2, p] = j; hl[3, p] = k; hl[4, p] = layer[p]
                hs[p] = strain[p]; hv[p] = visc[p] * iv; hr[p] = rate[p] * ir
            end
        end
    end end end end end
    pr = params(m, MJ.ViscosityRange(m), n, gx, gy, gz, 1.0, 1.0)
    # o calor de cisalhamento usa 4 η ε̇²/ρ: com η e ε̇ escalados, o fator vs*rs² volta na escala de shs
    pr = merge(pr, (shs = Float32(m.shear_heating_scale_factor * rs[]^2),))
    n > 0 && to_mesh3!(be, 256)(S, g.coor, g.layer, g.visc, g.rate, g.strain, g.lay, pr, Float32(vs); ndrange = n)
    sync(be)
    hS = host(S)
    # volta às unidades: taxa (rs), viscosidade (vs ou 1/vs)
    scale = (1.0, 1.0, rs[], 1.0, m.use_viscosity_harmonic_mean ? 1 / vs : vs, 1.0, 1.0, 1.0)
    MJ.PETSc.with_local_array!(L...) do arrays...
        for q in 1:8
            a = arrays[q]; sq = scale[q]
            Threads.@threads for c in eachindex(a); @inbounds a[c] = sq * Float64(hS[q, c]); end
        end
        for q in 9:11; fill!(arrays[q], 0.0); end
    end
    g.n_mesh += 1; g.n_mesh > 1 && (g.t_mesh += time() - t0)
    return true
end

"Liga as partículas na GPU (opção -metal_particles; -metal_particles_backend cpu: os mesmos núcleos na CPU)."
function install_metal_particles!(options)
    rest = String[]; on = false; backend = MetalBackend(); i = 1
    while i <= length(options)
        o = options[i]
        if o == "-metal_particles"; on = true
        elseif o == "-metal_particles_backend"; options[i+=1] == "cpu" && (backend = CPU())
        elseif o == "-metal_particles_check"; CHECK[] = true
        else push!(rest, o)
        end
        i += 1
    end
    on || return rest, nothing
    GP[] = GPUParticles(backend)
    MJ.PARTICLE_UPDATE_HOOK[] = checked_update
    MJ.PARTICLE_MESH_HOOK[] = checked_mesh
    return rest, GP[]
end

function report_particles(g::GPUParticles)
    MPI.Comm_rank(MPI.COMM_WORLD) == 0 || return
    @printf("metal_particles (processo 0, sem a 1ª chamada): %d atualizações (%.1f s, %.1f ms cada), %d somas na malha (%.1f s, %.1f ms cada)\n",
        g.n_update, g.t_update, 1e3g.t_update / max(g.n_update - 1, 1), g.n_mesh, g.t_mesh, 1e3g.t_mesh / max(g.n_mesh - 1, 1))
end

# ---- -metal_particles_check: na primeira chamada, compara com o código da CPU --------------------------------------
const CHECK = Ref(false)
const CHECK_AT = Ref(6)          # confere na 6ª atualização sem movimento (a velocidade inicial é zero)
const NCALL = Ref(0)
relerr(a, b) = (d = maximum(abs, a .- b; init = 0.0); s = maximum(abs, b; init = 0.0); MPI.Allreduce(d, max, MPI.COMM_WORLD) / max(MPI.Allreduce(s, max, MPI.COMM_WORLD), 1e-300))
function checked_update(args...; move = false, runge_kutta_4 = nothing, shallowest = MJ.no_melt(args[1]))
    swarm = args[4]; m = args[1]
    (CHECK[] && !move && supported(m)) || return gpu_update_particles3!(args...; move, runge_kutta_4, shallowest)
    (NCALL[] += 1) == CHECK_AT[] || return gpu_update_particles3!(args...; move, runge_kutta_4, shallowest)
    get(f) = MJ.with_field(copy, swarm, f, Float64)
    s0 = get("strain_fac")
    MJ.update_particles3!(args...; move, runge_kutta_4, shallowest)
    vc, rc, sc = get("geoq_fac"), get("strain_rate_fac"), get("strain_fac")
    MJ.with_field(a -> (a .= s0; nothing), swarm, "strain_fac", Float64)
    r = gpu_update_particles3!(args...; move, runge_kutta_4, shallowest)
    vg, rg, sg = get("geoq_fac"), get("strain_rate_fac"), get("strain_fac")
    lv = MPI.Allreduce(maximum(abs, log.(vg) .- log.(vc); init = 0.0), max, MPI.COMM_WORLD)
    rmax = MPI.Allreduce(maximum(rc; init = 0.0), max, MPI.COMM_WORLD)
    big = rc .> 1e-3rmax
    lvb = MPI.Allreduce(maximum(abs, (log.(vg) .- log.(vc))[big]; init = 0.0), max, MPI.COMM_WORLD)
    MPI.Comm_rank(MPI.COMM_WORLD) == 0 && @printf("metal_particles_check: máx. |Δ ln η| onde ε̇ > 1e-3 ε̇_máx: %.1e\n", lvb)
    ev, er, es = relerr(vg, vc), relerr(rg, rc), relerr(sg, sc)
    MPI.Comm_rank(MPI.COMM_WORLD) == 0 && @printf("metal_particles_check: atualização: viscosidade %.1e (máx. |Δ ln η| %.1e), taxa %.1e, deformação %.1e\n",
        ev, lv, er, es)
    return r
end
function checked_mesh(m, layers, swarm, da_Thermal, L)
    CHECK[] && supported(m) && NCALL[] >= CHECK_AT[] || return gpu_particles_to_mesh3!(m, layers, swarm, da_Thermal, L)
    MJ.PARTICLE_MESH_HOOK[] = nothing
    f = MJ.MeshFields(da_Thermal)                     # campos descartáveis: só para obter as somas da CPU em L
    MJ.particles_to_mesh3!(m, layers, swarm, da_Thermal, f)
    cpu = [MJ.PETSc.with_local_array!(copy, L[q]; write = false) for q in 1:8]
    MJ.PARTICLE_MESH_HOOK[] = checked_mesh
    gpu_particles_to_mesh3!(m, layers, swarm, da_Thermal, L)
    gpu = [MJ.PETSc.with_local_array!(copy, L[q]; write = false) for q in 1:8]
    errs = [relerr(gpu[q], cpu[q]) for q in 1:8]
    MPI.Comm_rank(MPI.COMM_WORLD) == 0 && println("metal_particles_check: somas na malha (rho, H, taxa, peso, η, κ, n, ε): ",
        join((@sprintf("%.1e", e) for e in errs), " "))
    CHECK[] = false
    return true
end
