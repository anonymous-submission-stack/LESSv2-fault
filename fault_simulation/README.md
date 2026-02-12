# Fault simulation

To build the benchmarking binaries type `./build.sh`.

To clean the built files type `./clean.sh`

Go to `bin` directory to find the executatble binaries. 

The binary executable files are of the form

`LESS_test_cat_<RESULT_TYPE>_FIP<FAULT_CATEGORY>_<PARAM>_faulted`

- `RESULT_TYPE`: This can have to value either `fault` or `secret`.
    - `fault` : This case calculates the number of faults to recover the full secret.
    - `secret`: This case calculates the number of secrets recovered from a single fault.

- `FAULT_CATEGORY`: This can have 11 possible values `1-8`, `9A`, `9B`, and `10`. These are fault injected at different locations.

- `PARAM`: This is of the form `n_t`, where `n` and `t` are LESS parameters.
