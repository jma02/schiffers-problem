# The two main manuscripts stay beside this file. Companion links in the
# PDFs are relative, so each finished PDF belongs beside its TeX source.
.PHONY: all counterexample finite-list walkthroughs supplements check-links check-lean check-profiles

all: counterexample finite-list
counterexample: one_wave_pair.pdf
finite-list: finite_list_short.pdf
walkthroughs: counterexample/one_wave_walkthrough.pdf finite-list/finite_list_walkthrough.pdf
supplements: $(patsubst %.tex,%.pdf,$(wildcard counterexample/*.tex finite-list/*.tex))

check-links:
	python3 verification/check_links.py

check-lean:
	bash verification/check_lean.sh

check-profiles:
	python3 verification/check_profiles.py 400
	python3 verification/check_degree_graph.py 150
	python3 verification/check_product_bernstein.py
	python3 verification/check_abel_product.py

finite_list_short.pdf: $(wildcard numerics/finite_list_*.pdf)
counterexample/one_wave_walkthrough.pdf: $(wildcard numerics/one_wave_*.pdf)

# Stage each pass away from the checked-in PDFs. A failed pass leaves
# the last readable copy in place and the diagnostic log under build/.
%.pdf: %.tex
	@mkdir -p "build/$(@D)"
	@echo "Typesetting $<"
	@for pass in 1 2 3 4; do \
		pdflatex -interaction=nonstopmode -halt-on-error -file-line-error \
			-output-directory="build/$(@D)" "$<" >"build/$*.stdout" || \
			{ tail -40 "build/$*.stdout"; exit 1; }; \
		if [ "$$pass" -ge 2 ] && ! grep -Eq 'Rerun to get|rerunfilecheck Warning' "build/$*.log"; then break; fi; \
	done
	@if grep -Ei 'Rerun to get|rerunfilecheck Warning|undefined (references|citations)' "build/$*.log"; then \
		echo "Unresolved references in $<. See build/$*.log"; exit 1; \
	fi
	@cp "build/$@" "$@"
