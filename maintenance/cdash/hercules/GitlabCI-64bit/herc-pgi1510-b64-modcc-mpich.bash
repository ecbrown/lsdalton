bname=$(basename "$0")
bname=${bname/.bash/}"_$CI_BUILD_REF_NAME"
##########
export LM_LICENSE_FILE=/opt/pgi/license.dat
source /opt/pgi/linux86-64/15.10/pgi.sh
source /opt/pgi/linux86-64/15.10/mpi.sh
export LD_LIBRARY_PATH=/opt/pgi/15.10/share_objects/lib64:$LD_LIBRARY_PATH
export DALTON_NUM_MPI_PROCS=6
export OMP_NUM_THREADS=2
export LSDALTON_DEVELOPER=1
#
wrk=$1
lib=lsdalton_$bname
git submodule update --init --recursive
#
if [ ! -d $bname ]
then
   ./setup --fc=mpif90 --cc=mpicc --cxx=mpic++ --mpi --omp --type=debug --int64 -DENABLE_DEC=ON -DENABLE_TENSORS=ON -DENABLE_RSP=OFF -DENABLE_XCFUN=OFF -DBUILDNAME="$bname" $bname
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
