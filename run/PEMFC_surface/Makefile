# openFuelCell2
# Multi-region, multiphysics simulation of fuel cells and electrolyzers.
# Derived from openFuelCell.
# Based on OpenFOAM.
# Copyright (C) 2026 Forschungszentrum Jülich GmbH
# SPDX-License-Identifier: GPL-3.0-or-later

# Case-local workflow. This directory can be copied and run independently.
# Mesh helpers are bundled in ./tools; no shared Makefile include is required.
RUN_TOOLS ?= $(CURDIR)/tools
SHELL := /bin/bash
.SHELLFLAGS := -eu -o pipefail -c
.DEFAULT_GOAL := help

SOLVER ?= openFuelCell
PYTHON ?= python3
MESH_ARGS ?=
PARTITION_ARGS ?=
SOLVER_ARGS ?=

.PHONY: help mesh meshForce prepare preprocessing importMesh salomeMesh \
        decompose parallel run srun plot reconstruct view viewAll clean clear

help:
	@printf '%s\n' \
	  'make mesh                  Prepare serial meshes and initial fields' \
	  'make preprocessing         Prepare regions from an existing main mesh mesh' \
	  'make parallel              Prepare co-located main/sub-mesh partitions' \
	  'make srun / run            Run the serial / parallel solver' \
	  'make reconstruct / view    Reconstruct / export main mesh and all regions' \
	  'make clean                 Delete generated meshes, fields and results' \
	  'make meshForce             Rebuild serial meshes with backup' \
	  'make importMesh UNV=FILE    Import and prepare a UNV mesh'

mesh:
	$(PYTHON) "$(RUN_TOOLS)/prepare_case.py" --case "$(CURDIR)" $(MESH_ARGS)

meshForce:
	$(MAKE) mesh MESH_ARGS="--force $(MESH_ARGS)"

prepare: mesh

# Replaces preprocessing.sh without regenerating the main mesh geometry.
preprocessing:
	$(PYTHON) "$(RUN_TOOLS)/prepare_case.py" --case "$(CURDIR)" --mesh existing $(MESH_ARGS)

importMesh:
	@test -n "$(UNV)" || { echo 'Specify UNV=/absolute/path/mesh.unv' >&2; exit 1; }
	$(PYTHON) "$(RUN_TOOLS)/prepare_case.py" --case "$(CURDIR)" --mesh unv --unv "$(UNV)" $(MESH_ARGS)

salomeMesh:
	salome -t salomeMesh.py
	$(MAKE) importMesh UNV=salome.unv

decompose parallel: mesh
	$(PYTHON) "$(RUN_TOOLS)/partition_case.py" --case "$(CURDIR)" $(PARTITION_ARGS)

run:
	nprocs=$$(foamDictionary system/decomposeParDict -entry numberOfSubdomains -value); \
	mpirun -np "$$nprocs" $(SOLVER) -parallel -fileHandler uncollated $(SOLVER_ARGS) | tee log.run

srun:
	$(SOLVER) $(SOLVER_ARGS) | tee log.run

plot:
	gnuplot ResidualPlot

reconstruct:
	# -allRegions selects named regions; process the default main mesh separately.
	reconstructParMesh -constant -fileHandler uncollated
	reconstructParMesh -allRegions -constant -fileHandler uncollated
	reconstructPar -fileHandler uncollated
	reconstructPar -allRegions -fileHandler uncollated

view:
	foamToVTK -latestTime
	foamToVTK -allRegions -latestTime

viewAll:
	foamToVTK
	foamToVTK -allRegions

# Explicit cleanup only: never a dependency of preparation or solver targets.
# Preserve initial templates, physical dictionaries and recovery backups.
# OpenFOAM CleanFunctions uses unset optional locals: disable nounset only in
# its subshell, retaining errexit/pipefail and strict checks in our own commands.
clear: clean
clean:
	@test -d ./0.orig -a -f ./system/controlDict -a -d ./constant || \
	  { echo 'Refusing cleanup outside a tutorial case with 0.orig' >&2; exit 1; }
	@test -n "$${WM_PROJECT_DIR:-}" || { echo 'Load OpenFOAM before cleanup' >&2; exit 1; }; \
	( \
	  set +u; \
	  . "$$WM_PROJECT_DIR/bin/tools/CleanFunctions"; \
	  cleanCase; \
	); \
	shopt -s nullglob; \
	rm -rf -- ./constant/polyMesh ./constant/*/polyMesh \
	  ./constant/cellID ./constant/cellDecomposition ./constant/cellToRegion \
	  ./constant/*/cellID ./constant/*/cellDecomposition ./constant/*/cellToRegion \
	  ./0 ./salome.unv ./.mesh-prepared.json ./.partition-prepared.json
