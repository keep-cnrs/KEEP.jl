# Local run of the jtcam-tex workflow (the reference build is CI: .github/workflows/jtcam-tex.yml).
#   make figures [FAST=1] [SECTIONS="analysis optimization"]   regenerate figs/ and tables/ (main.jl)
#   make check      compare the regenerated tables and macros with the committed ones (git HEAD)
#   make pdf        compile main.tex in a temporary directory and copy main.pdf here
#   make markers    list the TODO / FIXME / WARNING / DRAFT / QUESTION / \alter markers
#   make all        figures, check, pdf, markers
#   make clean      remove the temporary build directory only (never figs/, tables/ or main.pdf)
# FAST=1 runs main.jl --fast (workflow test only: the outputs are not the paper's, and `check`
# would then report differences).

JULIA    ?= julia --startup-file=no
BUILD    ?= $(or $(TMPDIR),/tmp)/jtcam-tex-build-$(USER)
SECTIONS ?=
FAST     ?=
ROOT     := $(abspath ../..)

.PHONY: all figures check pdf markers clean

all: figures check pdf markers

figures:
	cd $(ROOT) && $(JULIA) --project=applications/jtcam-paper -e 'import Pkg; Pkg.instantiate()'
	cd $(ROOT) && $(JULIA) --project=applications/jtcam-paper applications/jtcam-paper/main.jl $(SECTIONS) $(if $(FAST),--fast)

check:
	$(JULIA) --project=. web/check_results.jl

pdf:
	mkdir -p $(BUILD)
	latexmk -pdf -interaction=nonstopmode -outdir=$(BUILD) main.tex
	@if grep -E "(Reference|Citation).*undefined|There were undefined references|undefined citations" $(BUILD)/main.log; then \
	  echo "undefined references or citations in $(BUILD)/main.log"; exit 1; fi
	cp $(BUILD)/main.pdf .

markers:
	./markers.sh

clean:
	rm -rf $(BUILD)
