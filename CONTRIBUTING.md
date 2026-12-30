# Contributing

Creating ENV-file for current env:
```bash
pip install conda-lock
conda env export --no-builds | grep -v "prefix:" > environment.yml
conda create -n sage sage -c conda-forge
```

Creating lock file for linux:
```bash
conda env export --no-builds | grep -v "prefix:" > environment-lock.yml
```
