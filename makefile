CC      = gcc
CFLAGS  = -O2 -Wall -Isrc -fopenmp
LDFLAGS = -fopenmp -lfftw3_omp -lfftw3 -lm

SRC = src/main.c src/globals.c src/read_input.c src/init_microstructure.c \
      src/init_displacement.c src/elastic_solver.c
OBJ = $(SRC:.c=.o)
BIN = elastic_solver
RESULTS = Sigma.txt init.txt disp.txt output_params.txt

CASES = ni_matrix_al_precipitate al_matrix_ni_precipitate
EXAMPLE_OUTPUTS = $(foreach c,$(CASES), \
	results/ni_al/$(c)/Sigma.txt results/ni_al/$(c)/ana_stress.txt \
	results/ni_al/$(c)/output_params.txt results/ni_al/$(c)/S11.png \
	results/ni_al/$(c)/S22.png) \
	results/ni_al/S11_compare.png results/ni_al/S22_compare.png

all: $(BIN)

$(BIN): $(OBJ)
	$(CC) $(CFLAGS) $(OBJ) -o $(BIN) $(LDFLAGS)

src/%.o: src/%.c src/globals.h
	$(CC) $(CFLAGS) -c $< -o $@

run: $(BIN)
	./$(BIN)

# Regenerates the results/ni_al/ example: runs the solver and the matching
# analytical.c for each case, then re-plots both individually and overlaid.
# Source/config (analytical.c, input_params.txt) are left alone - only
# EXAMPLE_OUTPUTS above is regenerated.
examples: $(BIN)
	@for c in $(CASES); do \
		echo "== $$c =="; \
		./$(BIN) results/ni_al/$$c/input_params.txt results/ni_al/$$c/output_params.txt; \
		cp Sigma.txt results/ni_al/$$c/Sigma.txt; \
		( cd results/ni_al/$$c && gcc analytical.c -lm -o analytical && ./analytical && rm -f analytical ); \
	done
	python3 scripts/plot_stress.py results/ni_al/ni_matrix_al_precipitate/Sigma.txt \
		results/ni_al/ni_matrix_al_precipitate/ana_stress.txt 1.0e-6 \
		results/ni_al/ni_matrix_al_precipitate/ "Ni matrix / Al precipitate"
	python3 scripts/plot_stress.py results/ni_al/al_matrix_ni_precipitate/Sigma.txt \
		results/ni_al/al_matrix_ni_precipitate/ana_stress.txt 1.0e-6 \
		results/ni_al/al_matrix_ni_precipitate/ "Al matrix / Ni precipitate"
	cd results/ni_al && python3 ../../scripts/plot_stress_compare.py \
		ni_matrix_al_precipitate "Ni matrix / Al precipitate" \
		al_matrix_ni_precipitate "Al matrix / Ni precipitate" 1.0e-6 ""

clean:
	rm -f $(OBJ) $(BIN) $(RESULTS) $(EXAMPLE_OUTPUTS)

.PHONY: all run examples clean
