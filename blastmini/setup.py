from setuptools import setup, find_packages

setup(
    name="blastmini",
    version="1.0.0",
    description="A minimal BLAST-like tool for nucleotide sequence search",
    author="gwx,xbt",
    packages=find_packages(),
    entry_points={
        "console_scripts": [
            "blastmini = blastmini.blastmini:main",
        ],
    },
    python_requires=">=3.7",
)