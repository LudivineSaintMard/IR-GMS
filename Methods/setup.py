from distutils.core import setup
from distutils.extension import Extension

import numpy
from Cython.Build import cythonize

ext_modules = [
    Extension(
        "svf",
        ["svf.pyx"],
        extra_compile_args=["-fopenmp","-O3"],
        extra_link_args=["-fopenmp"],
    ),
]

setup(
    name="SVF",
    ext_modules=cythonize(ext_modules),
    include_dirs=[numpy.get_include()],
    script_args=["build_ext"],
    options={"build_ext": {"inplace": True}},
)
