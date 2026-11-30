# start-ss
RNA secondary structures around the start codon.

## Environments

Create:
```bash
mamba env create -f scripts-env.yml
```

Activate:
```bash
mamba activate start-ss-scripts
```

Update
```bash
mamba env update -f scripts-env.yml --prune
```

## Tests

The tests cover RNA dot-bracket validation and the number of human base pairs
missing from another structure. Activate the scripts environment, then run all
tests from the repository root:

```bash
mamba activate start-ss-scripts
pytest
```
