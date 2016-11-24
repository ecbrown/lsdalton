bname=$(basename "$0")
bname=${bname/.bash/}
##########
source /opt/intel/compilers_and_libraries_2017/linux/bin/compilervars.sh intel64
source /opt/intel/compilers_and_libraries_2017/linux/mkl/bin/mklvars.sh intel64
source /opt/intel/compilers_and_libraries_2017/linux/mpi/bin64/mpivars.sh
export MATH_ROOT=$MKLROOT
export CTEST_PROJECT_NAME=LSDALTON
export DALTON_TMPDIR=SCRATCHDIRINTEL
export OMP_NUM_THREADS=2
export DALTON_NUM_MPI_PROCS=1
export CTEST_MAKE_NUM_PROCS=3
export LSDALTON_DEVELOPER=1
#
wrk=$1
lib=lsdalton_$bname
export DALTON_TMPDIR=$wrk/$lib/$bname/tmp
#
if [ ! -d $wrk/$lib ]
then
   cd $wrk
   git clone --recursive git@gitlab.com:dalton/lsdalton.git $lib
fi
#
cd $wrk/$lib
#
if [ ! -d $wrk/$lib/$bname ]
then
    ./setup --fc=ifort --cc=icc --cxx=icpc --omp --type=debug --check -DENABLE_DEC=ON -DENABLE_TENSORS=ON build-debug
fi
if [ ! -d $DALTON_TMPDIR ]
then
   mkdir $DALTON_TMPDIR
fi
#
cd $bname
#
ctest -D Nightly -L linsca
