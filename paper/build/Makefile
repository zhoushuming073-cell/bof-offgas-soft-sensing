# Reproducible Build Makefile for Manuscript V0.1 (paper-production)

SHELL := /bin/bash

.PHONY: all manuscript assets clean

all: assets manuscript

assets:
	python3 ../tables/generate_tables.py
	python3 ../figures/generate_figures.py

manuscript:
	bash ./build_paper.sh

clean:
	rm -rf ./latex_aux
