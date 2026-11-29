<p align="center">
  <img src="http://editeodoro.github.io/Bbarolo/files/bbarolo.jpg" alt="BBlogo"/>
</p>

BBarolo is a 3D fitting tool to derive the kinematics of galaxies from emission-line observations.


## Dependencies (BBarolo 1.8)

Needed: FFTW3, WCSLIB, CFITSIO.

Optional: GNUPLOT, PYTHON with ASTROPY (for output plots), QT Kit (for the GUI)


## Installing BBarolo 1.8

Clone the repository:

````
git clone -b master --single-branch https://github.com/editeodoro/Bbarolo
cd Bbarolo
````

Compile:
````
./configure
make
make install
````
Last command is optional to install BBarolo executable in a given path (default /usr/local/bin).


To compile the GUI (optional):
````
make gui
````

To install Python wrapper pyBBarolo:
````
make pybbinst
````


## Building the library with CMake

CMake (3.20 or newer) builds the BBarolo library (`libbbarolo`, without the executable and the GUI):

````
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
cmake --install build --config Release --prefix <install directory>
````

Options:

| Option | Default | Description |
| --- | --- | --- |
| `BUILD_SHARED_LIBS` | `ON` | Shared library (`OFF`: static library). |
| `BBAROLO_THROW_ON_ERROR` | `OFF` | Throw `bbarolo::Error` on fatal errors instead of terminating the process. |
| `BBAROLO_USE_OPENMP` | `ON` | Multi-threading with OpenMP, if the compiler supports it. |

If CFITSIO, WCSLIB or FFTW3 are not found in the default locations (or in `CMAKE_PREFIX_PATH`), give their
directories with `CFITSIO_INCLUDE_DIR`, `CFITSIO_LIBRARY_DIR`, `WCSLIB_INCLUDE_DIR` (the parent directory of
`wcslib/wcs.h`), `WCSLIB_LIBRARY_DIR`, `FFTW3_INCLUDE_DIR` and `FFTW3_LIBRARY_DIR`.
