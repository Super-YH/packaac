@echo off
setlocal enabledelayedexpansion

set CFLAGS=-O4 -Wall -W -DNDEBUG -mavx2
set INCLUDES=-Ipaac

set SRCS=^
basicop2.c ^
count.c ^
oper_32b.c ^
bitbuffer.c ^
aacenc.c ^
aac_ram.c ^
aac_rom.c ^
adj_thr.c ^
band_nrg.c ^
bitenc.c ^
bit_cnt.c ^
block_switch.c ^
channel_map.c ^
dyn_bits.c ^
fft.c ^
grp_data.c ^
interface.c ^
line_pe.c ^
ms_stereo.c ^
pre_echo_control.c ^
psy_configuration.c ^
psy_main.c ^
qc_main.c ^
quantize.c ^
sf_estim.c ^
spreading.c ^
stat_bits.c ^
stprepro.c ^
tns.c ^
tns_param.c ^
transform.c ^
lookahead.c ^
dsp_fft32x32s.c ^
intrinsics.c ^
transcendent.c ^
transcendent_enc.c ^
vector.c ^
downsample_FIR.c ^
bit_sbr.c ^
code_env.c ^
env_bit.c ^
env_est.c ^
fram_gen.c ^
freq_sca.c ^
invf_est.c ^
mh_det.c ^
nf_est.c ^
qmf_enc.c ^
rdo_cutoff.c ^
sbr_main.c ^
sbr_misc.c ^
sbr_ram.c ^
sbr_rom.c ^
ton_corr.c ^
tran_det.c ^
adts.c ^
au_channel.c ^
adts2mp4.c ^
main.c

echo Compiling %SRCS%
gcc %CFLAGS% %INCLUDES% %SRCS% -o paac.exe

if %ERRORLEVEL% equ 0 (
    echo Build successful: paac.exe
) else (
    echo Build failed!
)
