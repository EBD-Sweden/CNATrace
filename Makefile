.PHONY: fmt fmt-check check test pytest pycheck ci

fmt:
	cargo fmt --all

fmt-check:
	cargo fmt --all -- --check

check:
	cargo check --all-targets

test:
	cargo test

pytest:
	python3 -m unittest discover -s pytests -p 'test_*.py'

pycheck:
	python3 -m py_compile scripts/*.py viewer/*.py pytests/*.py

ci: pycheck fmt-check check test pytest
