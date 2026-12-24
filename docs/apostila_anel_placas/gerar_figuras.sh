#!/bin/sh
# quadros de temperatura, anomalia térmica e litologia de todos os cenários
PY="/opt/miniconda3/envs/tapioca/bin/python -W ignore paineis.py"; C=$HOME/opt/anel_conveccao_200Myr/resultados; F=$HOME/opt/anel_fases; P=$HOME/opt/anel_placas
$PY figuras/anel_conveccao.jpg $C 10 28 101 200 &
$PY figuras/anel_sem_fases.jpg $F/sem 45 200 1230 --amax 800 &
$PY figuras/anel_fases.jpg $F/fase 45 200 1230 --amax 800 &
$PY figuras/anel_forte.jpg $F/forte 45 200 1230 --amax 800 &
wait
$PY figuras/anel_latente.jpg $F/latente 45 200 1230 --amax 800 &
$PY figuras/anel_placas_grossa.jpg $P/anel360_placas 0 19 &
$PY figuras/setor_rifte.png $P/piloto_d 0 15 35 59 &
$PY figuras/setor_densa100.png $P/d80_100 20 42 59 &
wait
$PY figuras/setor_sem_reacao.png $P/sem_ecl_150 0 59 &
$PY figuras/setor_reta.png $P/ecl_150 20 40 59 &
$PY figuras/setor_morb.png $P/video_morb 20 40 59 &
$PY figuras/setor_prot.png $P/video_prot 20 40 59 &
wait
$PY figuras/setor_arq.png $P/video_arq 20 40 59 &
$PY figuras/setor_fases15.png $P/fase_s1 20 40 59 &
$PY figuras/setor_fases24.png $P/fase_24 20 40 59 &
$PY figuras/setor_latente15.png $P/lat_s1 20 40 59 &
wait
$PY figuras/setor_latente24.png $P/lat_24 20 40 59 &
$PY figuras/setor_ref15.png $P/ref15_lat 0 20 30 58 &
$PY figuras/setor_ref7.png $P/ref7_lat 0 20 32 58 &
$PY figuras/zoom_ref7.png $P/ref7_lat 10 20 30 --zoom &
wait
$PY figuras/zoom_ref15.png $P/ref15_lat 10 20 24 --zoom &
$PY figuras/zoom_lat_grossa.png $P/lat_s1 10 20 40 --zoom &
$PY figuras/anel_placas_ref.jpg $P/anel360_ref 0 15 34 &
$PY figuras/setor_ref7_sem.png $P/ref7_sem 0 20 32 58 &
$PY figuras/setor_ref7_fase.png $P/ref7_fase 0 20 32 58 &
wait
