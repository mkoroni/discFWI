#!/bin/bash
# set_parfile.sh - put the SPECFEM Par_file into one of three modes.
# Run from the specfem3d_globe folder:
#     bash /path/to/discFWI/specfem/set_parfile.sh forward
#     bash /path/to/discFWI/specfem/set_parfile.sh kernel
#     bash /path/to/discFWI/specfem/set_parfile.sh prem_test
# It only changes the lines named below and prints them at the end.

MODE=$1
P=DATA/Par_file
# setp NAME VALUE: replace the line "NAME = ..." in the Par_file.
# (sed -i.bak works with both Linux sed (Daint) and macOS sed; the .bak copy is removed)
setp(){ sed -i.bak "s|^$1 *=.*|$1 = $2|" $P && rm -f $P.bak; }

# ---------------------------------------------------------------- settings
# resolution: NEX = 256 gives a shortest period of roughly 17 s (we filter at 22 s)
# (the mesher prints the exact value in OUTPUT_FILES/output_mesher.txt)
# NEX must be a multiple of 16 and of 8*NPROC; ranks = 6 * NPROC_XI * NPROC_ETA
NEX=256
NPROC=2                    # 6*2*2 = 24 ranks = 24 GPUs = 6 nodes

common(){
  setp NCHUNKS 6
  setp NEX_XI $NEX ; setp NEX_ETA $NEX
  setp NPROC_XI $NPROC ; setp NPROC_ETA $NPROC
  setp MODEL full_sh                      # S20RTS + CRUST2.0 + T410/T660 from DATA/full_sphericalharmonic_model
  for p in OCEANS ELLIPTICITY TOPOGRAPHY GRAVITY ROTATION ATTENUATION; do setp $p .true.; done
  setp ABSORBING_CONDITIONS .false.
  setp UNDO_ATTENUATION .true.            # exact kernels with attenuation
  setp PARTIAL_PHYS_DISPERSION_ONLY .false.
  setp RECORD_LENGTH_IN_MINUTES 50.d0     # SS at 160 deg arrives at ~2670 s; the stacks need +100 s and room for the taper
  setp NTSTEP_BETWEEN_OUTPUT_SAMPLE 1     # adjoint sources need the full time axis
  setp OUTPUT_SEISMOS_ASCII_TEXT .true.
  setp ROTATE_SEISMOGRAMS_RT .false.      # we rotate ourselves (step 04)
  setp ADIOS_ENABLED .false. ; setp HDF5_ENABLED .false.
  setp GPU_MODE .true. ; setp GPU_RUNTIME 1
  setp GPU_PLATFORM '*' ; setp GPU_DEVICE '*'   # CUDA matches GPU_DEVICE against the GPU name; '*' = any (GH200 is not 'Tesla')
  # memory per MPI rank for UNDO_ATTENUATION (SPECFEM's Par_file advice for GPU runs:
  # use 100 % of an estimate of the FREE memory). One rank per GH200 module; 60 GB is
  # deliberately below what one module has. Check once on a compute node with: free -g
  setp PERCENT_OF_MEM_TO_USE_PER_CORE 100.d0
  setp MEMORY_INSTALLED_PER_CORE_IN_GB 60.d0
}

case $MODE in
  forward)
    common
    setp SIMULATION_TYPE 1
    setp SAVE_FORWARD .true. ;;
  kernel)
    common
    setp SIMULATION_TYPE 3
    setp SAVE_FORWARD .false. ;;
  prem_test)
    setp SIMULATION_TYPE 1 ; setp SAVE_FORWARD .false.
    setp NCHUNKS 6 ; setp NEX_XI 64 ; setp NEX_ETA 64 ; setp NPROC_XI 1 ; setp NPROC_ETA 1
    setp MODEL 1D_isotropic_prem
    # 6 chunks = whole Earth: ABSORBING_CONDITIONS must be .false. (SPECFEM stops otherwise)
    for p in OCEANS ELLIPTICITY TOPOGRAPHY GRAVITY ROTATION ATTENUATION ABSORBING_CONDITIONS UNDO_ATTENUATION ADIOS_ENABLED HDF5_ENABLED; do setp $p .false.; done
    setp OUTPUT_SEISMOS_ASCII_TEXT .true.
    setp GPU_MODE .true. ; setp GPU_RUNTIME 1 ; setp GPU_PLATFORM '*' ; setp GPU_DEVICE '*'
    setp RECORD_LENGTH_IN_MINUTES 15.d0 ;;
  *)
    echo "usage: set_parfile.sh forward | kernel | prem_test" ; exit 1 ;;
esac

grep -E "^(SIMULATION_TYPE|SAVE_FORWARD|NCHUNKS|NEX_XI|NEX_ETA|NPROC_XI|NPROC_ETA|MODEL|OCEANS|ELLIPTICITY|TOPOGRAPHY|GRAVITY|ROTATION|ATTENUATION|UNDO_ATTENUATION|PARTIAL_PHYS_DISPERSION_ONLY|RECORD_LENGTH_IN_MINUTES|NTSTEP_BETWEEN_OUTPUT_SAMPLE|GPU_MODE|GPU_DEVICE|ABSORBING_CONDITIONS|MEMORY_INSTALLED_PER_CORE_IN_GB|PERCENT_OF_MEM_TO_USE_PER_CORE|ADIOS_ENABLED|HDF5_ENABLED) " $P
