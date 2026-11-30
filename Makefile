.PHONY: lint test day1 prep-stop2 coordinates all figures paper

lint:
	uv run ruff check src tests

test:
	uv run pytest

day1: lint test
	uv run tair12audit day1

prep-stop2: lint test
	uv run tair12audit prep-stop2

coordinates: lint test
	uv run tair12audit coordinates

all: lint test
	uv run tair12audit all

figures:
	uv run tair12audit figures

paper:
	uv run tair12audit paper

zenodo:
	uv run tair12audit zenodo
