# PascalX build

`assets/pascalx-79ecec6.tar.gz` contains the required source files and license
from BergmannLab/PascalX commit `79ecec69cfc119dca2a4f19c3c43ae0fef57767b`
(version 0.0.5, AGPL-3.0). The build patches the two upstream rsID-only filters
so this pipeline can use CHR:POS:REF:ALT identifiers. Update the archive and the
patch checks together when upgrading PascalX.

All three PascalX processes use `modules/local/pascalx/environment.yml`.
The build emits a task-local Python package and native libraries instead of
modifying the shared Conda environment. Its import check covers the libraries
used by PascalX and the pipeline's wrappers. Scoring additionally checks an
actual CuPy operation when GPU mode is enabled. GPU mode requires a compatible
NVIDIA driver on the selected node.
