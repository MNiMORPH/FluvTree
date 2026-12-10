# Tests

The tests are divided into two tiers. Each test in the default tier checks one
mechanism using the smallest case that exercises it, and runs in a few seconds
at most. The long tier (`@pytest.mark.long`) contains full model runs. These
include multi-year simulations, comparisons with GRLP and SRLP, and
comparisons with stored reference solutions.

To run the tests from the root FluvTree directory, use:

```sh
pip install pytest

# The default tier, using 4 cores
python tests/run_tests.py -j 4
# Both tiers
python tests/run_tests.py --all
# List the named subsets of tests and the files in each
python tests/run_tests.py --list

# If you do not set -j, the tests will use 8 cores.
```
