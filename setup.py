# -*- coding: utf-8 -*-
__version__ = '0.52.0' # Time-stamp: <2026-12-08T10:23:18Z>
## Language: Japanese/UTF-8

from setuptools import setup, find_packages

setup(name='sympy_matrix_tools',
      version=__version__,
      description='Some tools for sympy matrices.',
      author='JRF',
      url='https://github.com/JRF-2018/sympy_matrix_tools',
      packages=find_packages(exclude=['tests']),
      install_requires=['sympy>=1.14'],)
