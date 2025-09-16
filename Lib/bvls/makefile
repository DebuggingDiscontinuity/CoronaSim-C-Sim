
object = bvls.o bvls_test.o

CFLAGS = -O3 -m64 -w -fopenmp
LIBS   = -lm -ldl -fopenmp -lgfortran

all: bvls-test


bvls-test: $(object)
	gfortran -O3 -m64 -o bvls-test $(object) ${LIBS}
	ar cr libBVLS.a bvls.o
	cp libBVLS.a ../../

bvls.o: bvls.f90
	gfortran -O3 -c bvls.f90
bvls_test.o: bvls_test.f90
	gfortran -O3 -c bvls_test.f90

clean:
	rm -rf *.o *~ 


