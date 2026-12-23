# insertsize

[![GitHub release](https://img.shields.io/github/v/release/grenaud/insertsize)](https://github.com/grenaud/insertsize/releases/latest)
[![install with bioconda](https://img.shields.io/conda/vn/bioconda/insertsize.svg?label=bioconda&color=brightgreen)](https://bioconda.github.io/recipes/insertsize/README.html)
[![Bioconda downloads](https://img.shields.io/conda/dn/bioconda/insertsize.svg?label=bioconda%20downloads)](https://anaconda.org/bioconda/insertsize)
[![Ubuntu PPA](https://img.shields.io/badge/Ubuntu%20PPA-grenaud%2Finsertsize-E95420.svg?logo=ubuntu&logoColor=white)](https://launchpad.net/~grenaud/+archive/ubuntu/insertsize)
[![nf-core module](https://img.shields.io/badge/nf--core-module-24B064.svg)](https://nf-co.re/modules/insertsize)
[![License](https://img.shields.io/github/license/grenaud/insertsize)](LICENSE)
[![How to cite](https://img.shields.io/badge/how%20to-cite-blue.svg)](#how-to-cite)

This program produces the insert size for a BAM file.

To build the software simply tyoe:

    cd src/
    make

To check the build against the small test set in `test/`:

    cd src/
    make test

See [test/README.md](test/README.md) for what the test data covers.

## Install with Bioconda

On Linux x86-64 with [Bioconda](https://bioconda.github.io/) set up:

    conda install -c bioconda insertsize

## Install with Homebrew

On macOS or Linux with [Homebrew](https://brew.sh/):

    brew install grenaud/tap/insertsize

## Install on Ubuntu

On Ubuntu 24.04 LTS (noble) and 26.04 (resolute), install insertsize from the author's [Launchpad PPA](https://launchpad.net/~grenaud/+archive/ubuntu/insertsize):

    sudo add-apt-repository ppa:grenaud/insertsize
    sudo apt update
    sudo apt install insertsize

The package installs the `insize` command and `insize-plot`, the plotting script.

## How to cite

insertsize has no accompanying paper. If you use it, please cite this repository:

> Renaud G. insertsize. https://github.com/grenaud/insertsize

BibTeX:

```bibtex
@misc{Renaud_insertsize,
  author       = {Renaud, Gabriel},
  title        = {{insertsize}: insert size from {BAM} files},
  year         = {2026},
  howpublished = {\url{https://github.com/grenaud/insertsize}}
}
```

## License

Copyright Gabriel Renaud. insertsize is free software, released under the GNU General Public License, version 3 or later (GPL-3.0-or-later). See [LICENSE](LICENSE).
