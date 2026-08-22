SHELL = /bin/sh

compops = -g   
#compops =   -O3 -mtune=pentium4 -march=i686 -Wall\
            -Wfloat-equal -Wshadow -Winline
#compops =  -O3 -march=nocona -floop-optimize2 -funroll-loops\
           -fomit-frame-pointer -pipe -Wall\
           -Wfloat-equal -Wshadow -Winline
#linkops =  -lfftw3 -lm
linkops =  -lfftw3_omp -lfftw3 -lm

# default compiler is gcc

CC = gcc $(compops)

# List of source files

sources = spino5.c get_input_spino2.c ran1.c init_conf.c  out_conf.c\
	  inverse.c calc_uzero.c inhomelast.c  

# List of object files

objects = $(sources:.c=.o) 

# List of header files

headers = binary.h

# 
# c@ current target
# c< source of the current target
all:binorder
binorder: $(objects) $(headers) 
	 gcc $(objects) $(linkops) -o binorder 

spino5.o:binary.h
get_input_spino2.o:binary.h
ran1.o:binary.h
init_conf.o:binary.h
evolve.o:binary.h
outconf.o:binary.h
calc_uzero.o:binary.h
calc_uzero_plas.o:binary.h
inhomelast.o:binary.h
inhomelast_pl.o:binary.h
homoelast.o:binary.h
plastic.o:binary.h	
cal_schmid.o:binary.h	
# To remove the intermediate object files

clean:
	rm -rf *.o conf.* prof_gp.* 2Dprof.* 1Dprof.* 
install:
	cp binorder /home/saswata/bin/
# End of the makefile
