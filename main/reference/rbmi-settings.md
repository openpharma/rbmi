# rbmi settings

Define settings that modify the behaviour of the `rbmi` package

Each of the following are the name of options that can be set via:

    options(<option_name> = <value>)

### `rbmi.cache_dir`

Default = [`tempfile()`](https://rdrr.io/r/base/tempfile.html)

Directory to store compiled Stan models in to avoid having to
re-compile. If the environment variable `RBMI_CACHE_DIR` has been set
this will be used as the default value. Note that if you are running
rbmi in multiple R processes at the same time (that is say multiple
calls to `Rscript` at once) then there is a theoretical risk of the
processes breaking each other as they attempt to read/write to the same
cache folder at the same time. To avoid this potential issue it is
recommended to leave this value at the default which will result in a
unique cache for each process

Once a Stan model has been compiled or loaded from the cache, rbmi keeps
it in memory for the rest of the R session and re-uses it, keyed by the
model's full path in the cache directory. This avoids `rstan`
recompiling a model that is already loaded ("recompiling to avoid
crashing R session"). Note that:

- Changing `rbmi.cache_dir` during a session means models are looked up
  again under the new directory. They are compiled again if that
  directory has no cached copy.

- Models kept in memory are used even if the cache files are deleted or
  modified during the session. The cache is only read again in a new R
  session or for a different `rbmi.cache_dir`.

- Each R process has its own in-memory store. Another R process using
  the same cache directory while the session that compiled a model is
  still running, or a copy of that cache made during that time, will
  make `rstan` recompile the model. A cache filled by a session that has
  since ended can be re-used without recompiling.

### `rbmi.enable_cache`

Default = `TRUE`

If `TRUE` then the package will attempt to cache compiled Stan models to
the `rbmi.cache_dir` directory. If `FALSE` then the package will
re-compile the Stan model each time it is required. If the environment
variable `RBMI_ENABLE_CACHE` has been set this will be used as the
default value.

## Usage

``` r
set_options()
```

## Examples

``` r
if (FALSE) { # \dontrun{
options(rbmi.cache_dir = "some/directory/path")
options(rbmi.enable_cache = FALSE)
} # }
```
