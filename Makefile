# Project: shrivastava
# Makefile created by ouzdeville
CC       = gcc
OBJ      = gf.o rng.o matrix.o key_gen.o keccak.o util.o encapsulation.o poly.o decoding.o main.o
LINKOBJ  = gf.o rng.o matrix.o key_gen.o keccak.o util.o encapsulation.o poly.o decoding.o main.o
INCS     = 
CXXINCS  = 
BIN      = CentroSrivastava
LFLAGS=
CFLAGS= -c -Wall -I. 
RM       = rm -f

.PHONY: all all-before all-after clean clean-custom

all: all-before $(BIN) all-after

clean: clean-custom
	${RM} $(OBJ) $(BIN)

$(BIN): $(OBJ)
	$(CC) -O3 $(LINKOBJ) -o $(BIN) $(LIBS)

%.o: %.c
	$(CC) $(CPPFLAGS) $(CFLAGS) -c -o $@ $<
	
gen: clean-custom
	$(CC) main_genparams.c -o main_genparamss