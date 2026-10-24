# openFuelCell2
# Multi-region, multiphysics simulation of fuel cells and electrolyzers.
# Derived from openFuelCell.
# Based on OpenFOAM.
# Copyright (C) 2026 Forschungszentrum Jülich GmbH
# SPDX-License-Identifier: GPL-3.0-or-later

CASE ?= SOFC
MESH_ARGS ?=
# Normally each case uses its bundled tools. An explicit override is optional.
RUN_TOOLS ?=
TOOLS_OVERRIDE = $(if $(RUN_TOOLS),RUN_TOOLS="$(abspath $(RUN_TOOLS))")
PARTITION_ARGS ?=
CASES := $(patsubst %/Makefile,%,$(wildcard */Makefile CHT/*/Makefile))

.PHONY: help list mesh mesh-all parallel preprocessing clean clear srun run reconstruct view viewAll
help:
	@echo 'make mesh CASE=SOFC              Prepare one tutorial'
	@echo 'make mesh CASE=PEMFC MESH_ARGS=--force  Rebuild with backup'
	@echo 'make mesh-all                    Prepare all tutorials'
	@echo 'make list                        List tutorials'
	@echo 'make parallel CASE=SOFC          Prepare coupled parallel partitions'
	@echo 'make preprocessing CASE=SOFC     Prepare an existing parent mesh'
	@echo 'make clean CASE=SOFC             Delete generated case data (keeps backups)'

list:
	@printf '%s\n' $(CASES)

mesh:
	$(MAKE) -C "$(CASE)" mesh $(TOOLS_OVERRIDE) MESH_ARGS="$(MESH_ARGS)"

parallel preprocessing clean clear srun run reconstruct view viewAll:
	$(MAKE) -C "$(CASE)" $@ $(TOOLS_OVERRIDE) MESH_ARGS="$(MESH_ARGS)" PARTITION_ARGS="$(PARTITION_ARGS)"

mesh-all:
	@set -e; for case_dir in $(CASES); do \
	    $(MAKE) -C "$$case_dir" mesh $(TOOLS_OVERRIDE) MESH_ARGS="$(MESH_ARGS)"; \
	done
