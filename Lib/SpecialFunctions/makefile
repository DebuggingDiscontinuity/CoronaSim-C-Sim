WORKING_DIR_PATH =  $(PWD)

CC  := mpiCC
F77 := gfortran
FFLAG:= -c -O3 -funroll-loops -fPIC -pthread
CFLAG  := -c -O3 -funroll-loops -fPIC -pthread -std=c++0x

all: libSPFUN

zbesh.o: zbesh.f
	$(F77) $(FFLAG) zbesh.f
	
#cjyna.o: cjyna.for
#	$(F77) $(FFLAG) cjyna.for
#cjynb.o: cjynb.for
#	$(F77) $(FFLAG) cjynb.for
cjynab.o: cjynab.f
	$(F77) $(FFLAG) cjynab.f

libSPFUN: zbesh.o cjynab.o
	ar -r ./libSPFUN.a zbesh.o cjynab.o

clean:
	rm -rf *.a *.o *~
