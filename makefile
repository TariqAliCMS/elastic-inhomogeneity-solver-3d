CC      = gcc
CFLAGS  = -O2 -Wall -Isrc -fopenmp
LDFLAGS = -fopenmp -lfftw3_omp -lfftw3 -lm

SRC = src/main.c src/globals.c src/read_input.c src/init_microstructure.c \
      src/init_displacement.c src/elastic_solver.c
OBJ = $(SRC:.c=.o)
BIN = elastic_solver
RESULTS = Sigma.txt init.txt disp.txt output_params.txt

all: $(BIN)

$(BIN): $(OBJ)
	$(CC) $(CFLAGS) $(OBJ) -o $(BIN) $(LDFLAGS)

src/%.o: src/%.c src/globals.h
	$(CC) $(CFLAGS) -c $< -o $@

run: $(BIN)
	./$(BIN)

clean:
	rm -f $(OBJ) $(BIN) $(RESULTS)

.PHONY: all run clean
