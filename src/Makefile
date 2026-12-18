FC = gfortran
FFLAGS = -O2 -std=f2008 -Wall -Wextra
objects = settings.o walkers.o output.o main.o

.PHONY: all clean
all: epidemic

epidemic: $(objects)
	$(FC) $(FFLAGS) -o $@ $^

%.o: %.f90
	$(FC) $(FFLAGS) -c $<

walkers.o output.o: settings.o
main.o: settings.o walkers.o output.o

clean:
	rm -f epidemic *.mod *.o
