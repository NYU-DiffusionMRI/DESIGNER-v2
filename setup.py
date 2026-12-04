import os
from setuptools import setup, Extension, find_packages
from setuptools.command.build_ext import build_ext
from glob import glob

class CustomBuildExt(build_ext):
    def build_extension(self, ext):
        # Use system FFTW installation
        ext.include_dirs.append('/usr/local/include')
        ext.library_dirs.append('/usr/local/lib')
        super().build_extension(ext)

class get_pybind_include:
    """Helper class to determine the pybind11 include path"""

    def __str__(self):
        import pybind11
        return pybind11.get_include()

ext_modules = [
    Extension(
        "lib.rpg",
        ["rpg_cpp/unring_rpg_pybind.cpp"],
        include_dirs=[
            get_pybind_include(),
            '/usr/local/include',  # System FFTW headers
        ],
        library_dirs=[
            '/usr/local/lib',  # System FFTW libraries
        ],
        libraries=["fftw3", "fftw3_threads", "m"],
        extra_compile_args=["-std=c++11"],
    ),
]

# Package metadata and dependencies live in pyproject.toml.
# setup.py only handles what pyproject.toml can't express: the C++ extension and data_files.
setup(
        packages = find_packages(exclude=["tests", "tests.*"]),
        data_files=[('constant', glob('constant/*'))],
        include_package_data=True,
        ext_modules = ext_modules,
        cmdclass={"build_ext": CustomBuildExt},
        zip_safe = False,
)
