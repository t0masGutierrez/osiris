FC = gfortran
FFLAGS = -std=f2008 -Wall -Wextra -Werror -O2 -fcheck=all -ffpe-trap=invalid,zero,overflow

.PHONY: test
test:
	@set -eu; temp=$$(mktemp -d ./test.XXXXXXXX); \
	trap 'rm -rf "$$temp"' EXIT; \
	$(FC) $(FFLAGS) -J"$$temp" modes.f90 check.f90 -o "$$temp/check"; \
	"$$temp/check"; \
	if "$$temp/check" invalid >"$$temp/log" 2>&1; then exit 1; fi; \
	grep -q 'reduce the cylindrical time step' "$$temp/log"
