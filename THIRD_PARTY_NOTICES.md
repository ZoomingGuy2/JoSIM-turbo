# Third-party notices

JoSIM Turbo is based on [JoSIM by Johannes Delport](https://github.com/JoeyDelp/JoSIM).
The original copyright notice and MIT permission grant are in [LICENSE](LICENSE).

| Component | Source and terms |
|---|---|
| Cubic spline interpolation | [Tino Kluge's spline library](https://github.com/ttk592/spline), bundled in [`include/spline.h`](include/spline.h). The header retains its original copyright notice and GPL-2.0-or-later terms. [GPL version 2 text](LICENSES/GPL-2.0.txt) |
| CPM.cmake | [CPM.cmake](https://github.com/cpm-cmake/CPM.cmake) by Lars Melchior and contributors. The MIT license and copyright notice are reproduced in [`cmake/CPM.cmake`](cmake/CPM.cmake). |
| SuiteSparse | CMake fetches [pinned CMakeSuiteSparse sources](https://github.com/JoeyDelp/CMakeSuiteSparse/tree/f4bc35614c99dd1853a807108d18bb56ea6d9348). The fetched headers identify KLU and BTF as LGPL-2.1-or-later and AMD, COLAMD, and SuiteSparse_config as BSD-3-Clause. Their copyright notices and terms apply when redistributing those components. |
| Logarithm, sine and cosine for thermal noise | Methods and coefficients of [fdlibm](https://www.netlib.org/fdlibm/), Copyright (C) 1993 by Sun Microsystems, Inc. The notice is reproduced in [`src/VectorMath.cpp`](src/VectorMath.cpp). |

Binary builds include third-party code. The licenses of those components
also apply when distributing builds that incorporate them.
