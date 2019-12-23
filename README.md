[![pipeline status](https://gitlab.com/dalton/lsdalton/badges/master/pipeline.svg)](https://gitlab.com/dalton/lsdalton/pipelines)

Nightly runs on full testset: https://testboard.org/cdash/index.php?project=LSDalton

## Quick start

### Getting the source code

Clone the repository:
```
$ git clone --recursive https://gitlab.com/dalton/lsdalton.git
```

This will fetch the entire repository in a directory called *lsdalton*. By default
it checks out the master branch which is the main development branch. To
checkout a specific release version, run the following commands from inside the
*lsdalton* directory:
```
$ git checkout v2018.0
$ git submodule update
```
replacing *v2018.0* by the release version that you are interesed in. Note
that it is currently not possible to fetch all past releases.

### Satisfying build dependencies

At the very least, building LSDALTON requires:

* Fortran, C, and C++ compilers.
* the [CMake](https://cmake.org) build system generator.

The minimum version of CMake required is rather recent (3.14) and on many Linux distributions is not available as a system package.
On Linux, you can run the following commands to install CMake 3.14.7:
```
CMAKE_VERSION=3.14.7
target_path=$HOME/Deps/cmake/$CMAKE_VERSION
cmake_url="https://cmake.org/files/v${CMAKE_VERSION%.*}/cmake-${CMAKE_VERSION}-Linux-x86_64.tar.gz"
mkdir -p "$target_path"
curl -Ls "$cmake_url" | tar -xz -C "$target_path" --strip-components=1
export PATH=$HOME/Deps/cmake/$CMAKE_VERSION/bin${PATH:+:$PATH}
```

Alternatively, with
[Anaconda](https://docs.conda.io/projects/conda/en/latest/user-guide/install/index.html)
installed you can create a [Conda environment](https://docs.conda.io/projects/conda/en/latest/user-guide/tasks/manage-environments.html)
from the `environment.yml` file shipped alongside the code:
```
conda create --name lsdalton python=3.7 --yes
conda env update --name lsdalton --file environment.yml
```
The environment thus created will include all dependencies.

Some submodules might have additional dependencies and you should thus check
their installation instructions.

### Building the code

To build the code:
```
$ ./setup [--help]
$ cd build
$ make [-j4]
```

Run the test set:
```
$ ctest [-j4]
```

### Switching brnaches

To switch branch, run the following two commands from the *lsdalton* directory:
```
$ git checkout feature-branch
$ git submodule update
```
This can also be achieved in one step when you clone the repository:
```
$ git clone --recursive -b feature-branch https://gitlab.com/dalton/lsdalton.git
```

In case you did not include the `--recursive` argument when you cloned the
repository, it is necessary to run the following command from the *lsdalton*
directory before entering the *build* directory and running `make`:
```
$ git submodule update --init --recursive
```

Note that it is currently not practical to download the source using the
download button on GitLab, because it will not include the submodules that are
required to build LSDalton. Instead you should clone the repository as described
above.

## How to contribute

See Dalton Developer’s Guide: http://dalton-devguide.readthedocs.io

## Dalton links

- [Home page](http://daltonprogram.org/)
- [Forum](http://forum.daltonprogram.org/)
- [Article](http://onlinelibrary.wiley.com/doi/10.1002/wcms.1172/abstract)
