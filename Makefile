# Uses the adsk stubs from .venv/ (see requirements.txt) if present -
# otherwise falls back to system Python (the adsk tests are then skipped
# automatically, see test_bee_house_pattern.py).
PYTHON := $(shell [ -x .venv/bin/python3 ] && echo .venv/bin/python3 || echo python3)

.PHONY: help test symlink

help:
	@echo "Available targets:"
	@echo "  make test     - run all test_*.py in the repo"
	@echo "  make symlink  - symlink script/add-in folders into Fusion 360 (sync_symlinks.sh)"

test:
	@find . -name '.venv' -prune -o -name 'test_*.py' -print | while read -r f; do \
		echo "=== $$f ==="; \
		$(PYTHON) "$$f" || exit 1; \
	done

symlink:
	./sync_symlinks.sh
