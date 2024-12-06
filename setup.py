from setuptools import setup
import sys

setup_requires = ['setuptools']

if {'pytest', 'test', 'ptr'}.intersection(sys.argv):
    setup_requires.append('pytest-runner')

setup(description="nustar-pipeline",
      long_description=open('README.md').read(),
      version='0.2.24',
      include_package_data=True,
      setup_requires=setup_requires)
    