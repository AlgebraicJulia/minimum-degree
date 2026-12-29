# Benchmarks for "Minimum Degree Orderings in Linear Space and Conditionally Optimal Time".
# See README.md. Run from this directory.
#
#   make build     compile the C implementation (../c), AMD, MMD and the netlib routines,
#                  install the Julia packages
#   make test      correctness checks
#   make data      download the first test set now (otherwise on first use)
#   make data-large  download the second test set (about 40 GB)
#   make data-hollinger  download the third test set
#   make small     run the codes on the first test set (jl/small.txt)
#   make large     run the codes on the second test set (jl/large.txt; hours to days)
#   make hollinger run AMD, MED, MD, MEDa and MMD on the third test set (jl/hollinger.txt)
#   make chunk-*   the same in pieces for a cluster (slurm/submit.sh), then make merge
#   make machine   record the processor, compilers and revision in results/machine.txt
#   make tables    the tables and numbers of the paper, from results/2026-12-07, into tables/
#   make newtables the same from the results of a new run (results/*.jsonl)
#   make bench     make machine small large hollinger newtables
#   make clean     remove build products (keeps results)

JULIA   ?= julia
PYTHON  ?= python3
# the C codes (the C implementation, AMD and MMD) are compiled with the same compiler and flags
ifeq ($(origin CC),default)
CC       = clang
endif
CFLAGS  ?= -O3 -march=native
JL       = $(JULIA) --project=.

.PHONY: all build julia libs test data data-large data-hollinger bench machine small large hollinger tables newtables clean distclean checklibs merge

all: build

# ---------------------------------------------------------------- build
build: libs julia

LIBS = csrc/libmdo.so csrc/libamdo.so csrc/libmmdo.so netlib/libamdnl.so
libs: $(LIBS)

csrc/libmdo.so: csrc/mdo.c ../c/md.c ../c/md.h ../c/md_impl.h
	cd csrc && $(CC) $(CFLAGS) -fPIC -shared -fvisibility=hidden -DNDEBUG -I../../c \
		-o libmdo.so mdo.c -lm

csrc/libamdo.so: csrc/amdo.c csrc/amd_2.c
	cd csrc && $(CC) $(CFLAGS) -fPIC -shared -fvisibility=hidden -DNDEBUG -DNPRINT -DDLONG -I. \
		-o libamdo.so amdo.c amd_2.c amd_postorder.c amd_post_tree.c -lm

# Liu's MMD: GENMMD as translated to C in METIS 5.2.1 (libmetis/mmd.c, unmodified)
csrc/libmmdo.so: csrc/mmdo.c csrc/mmd.c csrc/metislib.h csrc/dense.h
	cd csrc && $(CC) $(CFLAGS) -fPIC -shared -fvisibility=hidden -I. \
		-o libmmdo.so mmdo.c mmd.c -lm

netlib/libamdnl.so: netlib/amdnl.c netlib/build.sh csrc/dense.h
	netlib/build.sh

julia:
	$(JL) -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'

test: libs
	$(JL) jl/test.jl

# ---------------------------------------------------------------- benchmarks
data:
	$(JL) jl/download.jl small

# the second test set (about 40 GB to download, and about 35 GB of binary graphs once converted;
# set SSMC_DATA to keep them elsewhere)
data-large:
	$(JL) jl/download.jl large

data-hollinger:
	$(JL) jl/download.jl hollinger

bench: machine small large hollinger newtables

machine:
	@mkdir -p results
	@sh slurm/machine.sh "$(CC) $(CFLAGS)" "$(JULIA)" > results/machine.txt
	@echo "wrote results/machine.txt"

small large: libs
	$(JL) jl/run_table.jl results/$@.jsonl $@

hollinger: libs
	METHODS=AMD,MED,MD,MEDa,MMD $(JL) jl/run_table.jl results/$@.jsonl $@

tables:
	$(PYTHON) analyze.py

newtables:
	RESULTS=results $(PYTHON) analyze.py

# ------------------------------------------------- the same in pieces, for a cluster
# make chunk-SET-N runs the codes on the N-th matrix of jl/SET.txt (SET is small, large or hollinger),
# and make chunk-SET-N-METHOD one code only; on the second set, chunk-large-N runs AMD, MED, MD,
# MEDa and MDa, and the slow codes (AMDEXA, AMDTRU and MMD, hours to days) run apart. Each piece writes
# results/chunks/, with a record of its machine; make merge assembles the result files.
# Build first (make build) on one node: the pieces do not rebuild anything, since several may
# run at once.
CH = results/chunks

checklibs:
	@for f in $(LIBS); do [ -f $$f ] || { echo "$$f missing: run make build first"; exit 1; }; done
	@mkdir -p $(CH)

define chunk
@set=$(word 2,$(subst -, ,$@)); spec=$*; i=$${spec%%-*}; m=$${spec#$$i}; m=$${m#-}; \
name=$$(grep -v '^#' jl/$$set.txt | sed -n "$${i}p" | cut -f1); \
[ -n "$$name" ] || { echo "no matrix $$i in jl/$$set.txt"; exit 1; }; \
if [ $$set = large ]; then all=AMD,MED,MD,MEDa,MDa; elif [ $$set = hollinger ]; then all=AMD,MED,MD,MEDa,MMD; \
else all=AMD,AMDEXA,AMDTRU,MMD,MED,MD,MEDa,MDa; fi; \
sh slurm/machine.sh "$(CC) $(CFLAGS)" "$(JULIA)" > $(CH)/machine_$${set}_$*.txt; \
MATRICES=$$name METHODS=$${m:-$$all} $(JULIA) --project=. jl/run_table.jl results/chunks/$${set}_$*.jsonl $$set
endef

chunk-small-%: checklibs
	$(chunk)

chunk-large-%: checklibs
	$(chunk)

chunk-hollinger-%: checklibs
	$(chunk)

merge:
	ls $(CH)/small_*.jsonl | sort -t_ -k2 -n | xargs cat > results/small.jsonl
	ls $(CH)/large_*.jsonl | sort -t_ -k2 -n | xargs cat > results/large.jsonl
	if ls $(CH)/hollinger_*.jsonl >/dev/null 2>&1; then ls $(CH)/hollinger_*.jsonl | sort -t_ -k2 -n | xargs cat > results/hollinger.jsonl; fi
	cp $(CH)/machine_small_1.txt results/machine.txt
	@echo "merged; the machine records of the pieces are in $(CH)/machine_*.txt"

# ---------------------------------------------------------------- clean
clean:
	rm -f csrc/*.so netlib/*.so netlib/*.o

distclean: clean
	rm -f netlib/amdexa.f netlib/amdtru.f
	rm -rf data
