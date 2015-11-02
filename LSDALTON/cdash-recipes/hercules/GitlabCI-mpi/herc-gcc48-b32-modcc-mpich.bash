bname=$(basename "$0")
bname=${bname/.bash/}"_$(branch | grep "*" | cut -d " " -f2)"
##########
source /opt/mpich-3.1.4-gnu-4.8/source.bash
export DALTON_NUM_MPI_PROCS=3
export OMP_NUM_THREADS=2
export CTEST_PROJECT_NAME=LSDALTON
export DALTON_TMPDIR=$(pwd)/tmp
#
wrk=$1
lib=lsdalton_$bname
git submodule update --init --recursive
#
if [ ! -d $bname ]
then
   ./setup --fc=mpif90 --cc=mpicc --cxx=mpic++ --mpi --omp --type=debug --check -DENABLE_DEC=ON -DENABLE_TENSORS=ON -DENABLE_RSP=OFF -DENABLE_XCFUN=OFF -DBUILDNAME="$bname" $bname
fi
if [ ! -d $DALTON_TMPDIR ]
then
   mkdir $DALTON_TMPDIR
fi
#
cd $bname
#
ctest -D Nightly --track GitLabCI -L ContinuousIntegration
exit $?
