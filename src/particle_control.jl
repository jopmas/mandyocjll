# Addition and removal of particles (Swarm_add_remove_2d). Include after rheology.jl.
# As in the C++ code, each call adds or removes at most one particle per element.

"Elements whose particles belong to this rank, according to the location rule."
function particle_elements(m, da_Veloc, location)
    si, sk, _, mi, mk, _ = Int.(LibPETSc.DMDAGetCorners(P, da_Veloc))
    location == :shim && return si:min(si + mi, m.Nx - 1)-1, sk:min(sk + mk, m.Nz - 1)-1
    # native: the element belongs to the owner of its upper right node (DMLocatePoints_DA_Regular)
    return max(si - 1, 0):si+mi-2, max(sk - 1, 0):sk+mk-2
end

"""
Ten candidate positions for a new particle in element (i, k). As in 3D (`candidate_points3`), they come from `unit_random`
with the step and the element, so they do not depend on the number of ranks or on the operating system. With
`cpp_order = true`, the sequence of the C++ code with 1 rank: `rand_r` of the C library, which differs between macOS
and Linux.
"""
function candidate_points(m, step, i, k; cpp_order = false)
    dx, dz = element_dx(m, i), element_dz(m, k)
    x0 = uniform_x(m) ? i * dx : node_x(m, i); z0 = uniform_z(m) ? k * dz - m.domain_depth : node_z(m, k)
    point(rx, rz) = (x0 + (0.5rx + 0.5) * dx, z0 + (0.5rz + 0.5) * dz)
    if cpp_order
        seed = Ref{Cuint}((UInt64(step) * 1234577 + UInt64(k) * UInt64(m.Nx) + UInt64(i)) % Cuint)   # cell_seed
        uniform() = 2.0 * Float32(ccall(:rand_r, Cint, (Ptr{Cuint},), seed)) / Float64(Float32(typemax(Int32))) - 1.0
        return [(rx = uniform(); rz = uniform(); point(rx, rz)) for _ in 1:10]
    end
    id = UInt64(k * (m.Nx - 1) + i)
    u(c) = 2 * (unit_random(UInt64(step), id, c) + 0.5) - 1
    return [point(u(2q), u(2q + 1)) for q in 1:10]
end

"Particles of the rank grouped by element: those of element (i, k) are order[first[c]:first[c+1]-1], with c = k*nx + i - lo + 1."
struct ParticleBuckets
    nx::Int; nz::Int                     # elements of the mesh
    lo::Int                              # first element, k*nx + i
    first::Vector{Int}
    order::Vector{Int}
end

"Groups the particles in the elements of the ids lo to hi, more if there are particles in others."
function ParticleBuckets(m, coor, lo, hi)
    e, nx, n = m.boundary_offset, m.Nx - 1, length(coor) ÷ 2
    cell = Vector{Int}(undef, n)
    foreach_particle(true, 1:n) do p
        x = clamp(coor[2p-1], e, m.Lx - e); z = clamp(coor[2p], e - m.domain_depth, -e)
        cell[p] = locate_z(m, z)[1] * nx + locate_x(m, x)[1]
    end
    n > 0 && ((a, b) = extrema(cell); lo = min(lo, a); hi = max(hi, b))
    first = zeros(Int, hi - lo + 2)
    for c in cell; first[c-lo+2] += 1; end
    first[1] = 1; cumsum!(first, first)
    order, next = zeros(Int, n), first[1:end-1]
    for p in 1:n; c = cell[p] - lo + 1; order[next[c]] = p; next[c] += 1; end
    return ParticleBuckets(nx, m.Nz - 1, lo, first, order)
end

"Particles of element (i, k), sorted by `by` (nothing: in the order of the rank)."
function element_particles(b::ParticleBuckets, i, k, by)
    c = k * b.nx + i - b.lo + 1
    0 <= i < b.nx && 0 <= k < b.nz && 1 <= c < length(b.first) || return Int[]
    members = b.order[b.first[c]:b.first[c+1]-1]
    return by === nothing ? members : sort!(members; by)
end

"Indices of the particles of the element or, if it is empty, of the closest neighboring elements."
function nearby_particles(buckets, i, k, by)
    own = element_particles(buckets, i, k, by)
    isempty(own) || return own
    for r in 1:5
        near = Int[]
        for kk in k-r:k+r, ii in i-r:i+r
            max(abs(ii - i), abs(kk - k)) == r && append!(near, element_particles(buckets, ii, kk, by))
        end
        isempty(near) || return near
    end
    return Int[]
end

"""
One pass: returns (added, removed), summed over all ranks. The two particles closest to each other always
tie in the removal: the C++ code breaks the tie by the order in the rank, and here it is broken by the position, so
the result does not depend on the number of ranks. `cpp_order = true` follows the C++ code in this and in the
candidates for the new particles.
"""
function add_remove_particles!(m, particle_swarm, da_Veloc, step; location = :native, cpp_order = false)
    coor = with_field(copy, particle_swarm, PIC_COORDINATES, Float64; write = false)
    nx = m.Nx - 1; xs, zs = particle_elements(m, da_Veloc, location)
    own = !isempty(xs) && !isempty(zs)
    buckets = ParticleBuckets(m, coor, own ? first(zs) * nx + first(xs) : nx * (m.Nz - 1), own ? last(zs) * nx + last(xs) : -1)
    by = cpp_order ? nothing : p -> (coor[2p-1], coor[2p])
    ppe = particles_per_element(m)                                  # particles_per_ele
    max_particles, min_particles = ppe + ppe ÷ 10 + 2, ppe - ppe ÷ 10 - 2
    particles_to_remove = Int[]                                     # p_remove
    new_coords, sources = NTuple{2, Float64}[], Int[]               # p_add_coor and source particle
    for c in 1:length(buckets.first)-1                              # k outer, i inner
        count = buckets.first[c+1] - buckets.first[c]
        min_particles <= count <= max_particles && continue
        k, i = divrem(c - 1 + buckets.lo, nx)
        # an empty element is filled if it belongs to this rank (not in a periodic mesh)
        count == 0 && (m.periodic_boundary || !(i in xs && k in zs)) && continue
        members = element_particles(buckets, i, k, by)
        if count > max_particles                                    # remove the one with the closest neighbor
            best, chosen = 1.0e40, 0
            for p in members
                d = 1.0e40
                for q in members
                    q == p && continue
                    d = min(d, (coor[2p-1] - coor[2q-1])^2 + (coor[2p] - coor[2q])^2)
                end
                d < best && ((best, chosen) = (d, p))
            end
            push!(particles_to_remove, chosen); count -= 1
        end
        if count < min_particles                                    # candidate farthest from the existing ones
            near = nearby_particles(buckets, i, k, by)
            isempty(near) && error("element ($i, $k) and its neighbors have no particles")
            best, chosen, source = 0.0, (0.0, 0.0), 0
            for (c, (x, z)) in enumerate(candidate_points(m, step, i, k; cpp_order))
                d, closest = 1.0e30, 0
                for (o, p) in enumerate(near)
                    d2 = (x - coor[2p-1])^2 + (z - coor[2p])^2 + (cpp_order ? 1e-12 * ((c - 1) + (o - 1) * 10.0) : 0.0)
                    d2 < d && ((d, closest) = (d2, p))
                end
                d > best && ((best, chosen, source) = (d, (x, z), closest))
            end
            push!(new_coords, chosen); push!(sources, source)
        end
    end
    # properties of the source particles, read before the removal
    properties = [(name, T, with_field(a -> a[sources], particle_swarm, name, T; write = false)) for (name, T) in
        (("layer", PInt), ("geoq_fac", Float64), ("strain_fac", Float64), ("strain_rate_fac", Float64),
        ((name, Float64) for name in melt_field_names(m))...)]
    isempty(particles_to_remove) && isempty(new_coords) || swarm_to_host!(particle_swarm)
    for p in sort(particles_to_remove; rev = true)
        LibPETSc.DMSwarmRemovePointAtIndex(petsclib, particle_swarm, PInt(p - 1))
    end
    if !isempty(new_coords)
        old = Int(LibPETSc.DMSwarmGetLocalSize(petsclib, particle_swarm))
        LibPETSc.DMSwarmAddNPoints(petsclib, particle_swarm, PInt(length(new_coords)))
        with_field(particle_swarm, PIC_COORDINATES, Float64) do a
            for (q, (x, z)) in enumerate(new_coords); a[2(old+q)-1] = x; a[2(old+q)] = z; end
        end
        for (name, T, values) in properties
            with_field(a -> (a[old+1:old+length(values)] = values; nothing), particle_swarm, name, T)
        end
        with_field(a -> (a[old+1:end] .= 0; nothing), particle_swarm, "itag", PInt)   # 0: not tracked
    end
    return Tuple(MPI.Allreduce([length(new_coords), length(particles_to_remove)], +, MPI.COMM_WORLD))
end
