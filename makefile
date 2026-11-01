
FEASTROOT = /home/laila/Packages/feast_4.0/FEAST/4.0
FEAST_LIB = -L${FEASTROOT}/lib/x64 #-lfeast
FEAST_INC = -I${FEASTROOT}/include

MKLROOT = /opt/intel/oneapi/mkl/2024.0
INC_MKL = -fopenmp -DMKL_LP64 -m64 -I$(MKLROOT)/include
LIB_MKL = $(MKLROOT)/lib/intel64/libmkl_scalapack_lp64.a -Wl,--start-group $(MKLROOT)/lib/intel64/libmkl_intel_lp64.a $(MKLROOT)/lib/intel64/libmkl_gnu_thread.a $(MKLROOT)/lib/intel64/libmkl_core.a $(MKLROOT)/lib/intel64/libmkl_blacs_intelmpi_lp64.a -Wl,--end-group -fopenmp -lpthread -lm

INC_VTK = -I/home/laila/Packages/VTK/include/vtk-5.8
LIB_VTK = -L/home/laila/Packages/VTK/lib/vtk-5.8 -lvtkIO -lvtkCommon -lvtkFiltering -lvtkDICOMParser -lvtkNetCDF -lvtkNetCDF_cxx -lvtkmetaio -lvtksqlite -lvtkpng -lvtkzlib -lvtkjpeg -lvtktiff -lvtkexpat -lvtksys
#MPI_DIR = /usr/include/mpich-3.2-x86_64
#INC_MPI = -I${MPI_DIR}
#LIB_MPI = -L/usr/lib64/openmpi/lib -L/usr/lib64/mpich-3.2/lib #-lmpi #-lmpichcxx #-lmpi_cxx

MPI_DIR = /usr/include/x86_64-linux-gnu/mpich
INC_MPI = -I${MPI_DIR}
LIB_MPI = -L/usr/lib64/openmpi/lib -L/usr/lib/x86_64-linux-gnu #-lmpi #-lmpichcxx #-lmpi_cxx

LAPACK_LIBS = -llapack -lrefblas
LPK_PATH = /home/laila/Downloads/lapack-3.12.1 

LIB_ALG = -L/home/laila/Packages/alglib-cpp/src -l:alglib.a #-l:ap.a -l:alglibinternal.a -l:alglibmisc.a -l:linalg.a -l:solvers.a -l:optimization.a -l:diffequations.a -l:specialfunctions.a -l:integration.a -l:statistics.a -l:interpolation.a -l:fasttransforms.a -l:dataanalysis.a
INC_ALG=-I/home/laila/Packages/alglib-cpp/src

INC_JMETAL = -I/usr/local/include/JMetalInc -std=c++11
JMETAL_LIB = -L/usr/local/lib -ljmetal -pthread -lm

object = basis.o camera.o dof.o green.o lyot.o main.o mask.o mesh.o params.o pupil.o quadrature.o simplex.o solver.o solver_krylov.o solver_lapack.o subs.o VTK_Wrap.o VTKIO.o zPackgmres.o kdirectionproblem.o caches.o #${INC_ALG}/ap.o #${INC_ALG}/alglibinternal.o ${INC_ALG}/alglibmisc.o ${INC_ALG}/linalg.o ${INC_ALG}/solvers.o ${INC_ALG}/optimization.o ${INC_ALG}/diffequations.o ${INC_ALG}/specialfunctions.o ${INC_ALG}/integration.o ${INC_ALG}/statistics.o ${INC_ALG}/interpolation.o ${INC_ALG}/fasttransforms.o ${INC_ALG}/dataanalysis.o
# newton.o 

CC     = g++
CFLAGS = -g -O3 -m64 -w  -fopenmp -std=c++11  ${INC_MKL} ${INC_MPI} $(FEAST_INC) $(INC_ALG) $(INC_JMETAL)
LIBS   = ${LIB_MKL} ${LIB_VTK} $(LIB_MPI) -L$(LPK_PATH) $(LAPACK_LIBS) ${LIB_ALG} ${JMETAL_LIB} -lm -ldl -fopenmp -L./ -lSPFUN -lBVLS -lgfortran ${FEAST_LIB}

# -fPIC

export MKL_THREADING_LAYER=GNU

all: Coronagraph-MoM

Coronagraph-MoM: $(object)
	$(CC) $(CFLAGS) -O3 -m64 -o Coronagraph-MoM $(object) -std=c++11 ${LIBS}
#	cp Coronagraph-MoM ../../../Numerical_Examples/

# -fPIC

basis.o: basis.cpp basis.h env_vars.h 
	$(CC) $(CFLAGS) -c basis.cpp
camera.o : camera.cpp mesh.h camera.h lyot.h pupil.h mask.h solver.h solver_krylov.h solver_lapack.h subs.h env_vars.h
	$(CC) $(CFLAGS) ${INC_VTK} -c camera.cpp
caches.o : caches.cpp caches.h array.h tinymat.h env_vars.h mesh.h solver.h solver_krylov.h solver_lapack.h subs.h quadrature.h basis.h simplex.h dof.h umfpack.h params.h green.h pupil.h
	$(CC) $(CFLAGS) ${INC_VTK}-c caches.cpp
dof.o: dof.cpp dof.h mesh.h env_vars.h 
	$(CC) $(CFLAGS) -c dof.cpp
green.o: green.cpp green.h env_vars.h tinymat.h
	$(CC) $(CFLAGS) -c green.cpp
kdirproblem.o : kdirproblem.cpp kdirproblem.h green.h caches.h
	$(CC) $(CFLAGS) ${JMETAL_LIB} -c kdirproblem.cpp
lyot.o : lyot.cpp mesh.h lyot.h pupil.h mask.h solver.h solver_krylov.h solver_lapack.h subs.h env_vars.h
	$(CC) $(CFLAGS) ${INC_VTK} -c lyot.cpp
main.o : main.cpp mesh.h pupil.h mask.h solver.h solver_krylov.h solver_lapack.h subs.h env_vars.h
	$(CC) $(CFLAGS) ${INC_VTK} -c main.cpp
mask.o : mask.cpp mesh.h pupil.h mask.h solver.h solver_krylov.h solver_lapack.h subs.h env_vars.h
	$(CC) $(CFLAGS) ${INC_ALG} ${INC_VTK} -c mask.cpp
mesh.o: mesh.cpp mesh.h subs.h env_vars.h 
	$(CC) $(CFLAGS) -c mesh.cpp
# newton.o: newton.cpp newton.h solver_lapack.h
#	$(CC) $(CFLAGS) -c newton.cpp
params.o: params.cpp params.h env_vars.h 
	$(CC) $(CFLAGS) -c params.cpp
pupil.o : pupil.cpp mesh.h pupil.h mask.h solver.h solver_krylov.h solver_lapack.h subs.h env_vars.h
	$(CC) $(CFLAGS) ${INC_VTK} -c pupil.cpp
quadrature.o: quadrature.cpp quadrature.h
	$(CC) $(CFLAGS) -c quadrature.cpp
simplex.o: simplex.cpp simplex.h subs.h mesh.h env_vars.h 
	$(CC) $(CFLAGS) -c simplex.cpp
solver.o: solver.cpp solver.h env_vars.h 
	$(CC) $(CFLAGS) -c solver.cpp
solver_krylov.o: solver_krylov.cpp solver_krylov.h env_vars.h numeric.h
	$(CC) $(CFLAGS) -c solver_krylov.cpp
solver_lapack.o: solver_lapack.cpp solver_lapack.h env_vars.h 
	$(CC) $(CFLAGS) -c solver_lapack.cpp
subs.o: subs.cpp subs.h env_vars.h 
	$(CC) $(CFLAGS) -c subs.cpp
VTK_Wrap.o: VTK_Wrap.cpp VTK_Wrap.h
	${CC} $(CFLAGS) ${INC_VTK} -c VTK_Wrap.cpp
VTKIO.o: VTKIO.cpp VTKIO.h
	${CC} $(CFLAGS) ${INC_VTK} -c VTKIO.cpp
zPackgmres.o: zPackgmres.f
	gfortran -O3 -c zPackgmres.f

clean:
	rm -rf *.o *~ 


