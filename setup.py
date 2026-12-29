from __future__ import print_function 
try:
    from setuptools import setup
except ImportError:
    from distutils.core import setup
import iAnnotateSV

setup(
      name='iAnnotateSV',
      version=iAnnotateSV.__version__,
      description='The module helps to annotate structural variants called using NGS on human.',
      long_description='See Readme',
      include_package_data=True,
      url='https://github.com/rhshah/iAnnotateSV',
       download_url = 'https://github.com/rhshah/iAnnotateSV/tarball/1.7.0', 
      author=iAnnotateSV.__author__,
      author_email='rons.shah@gmail.com',
      license=iAnnotateSV.__license__,
      platforms='any',
      packages=['iAnnotateSV'],
      python_requires='>=3.11',
      install_requires=[
          'numpy==2.4.6',
          'openpyxl==3.1.5',
          'pandas==3.1.2',
          'coloredlogs==15.0.1',
      ],
      zip_safe=False,
      classifiers=(
        'Programming Language :: Python',
        'Programming Language :: Python :: 3.11',
        'Programming Language :: Python :: 3.12',
        'Programming Language :: Python :: 3.13',
        'Programming Language :: Python :: 3.14',
        'License :: OSI Approved :: Apache Software License',
        'Operating System :: OS Independent',
        'Intended Audience :: Science/Research',
        'Topic :: Scientific/Engineering :: Bio-Informatics',
        'Development Status :: 5 - Production/Stable'
        ),
      )
