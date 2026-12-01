# RWGS structural performance investigation

Run on the same pinned Bilt version as the process example:

```sh
uv run python -m scripts.profile_rwgs --timeout 12
uv run python -m scripts.profile_rwgs --case process-fresh --timeout 60
uv run pytest tests/test_rwgs.py -vv --durations=0 -o faulthandler_timeout=10
```

Each case starts in a new Python process. The cold request includes planning,
compilation and execution (with cProfile overhead); subsequent measurements
use fresh system instances with the same implementation and input domains,
so they can reuse compilation caches but not the previous instance's outputs.
Profile tables show cumulative timings and search/linear-realisation call counts.
A timeout prints periodic Python stack traces and continues to the next case.
Worker startup and profiling are included in the wall-clock timeout.

The reduced carbon loop uses the actual process equations; its comparison
uses the analytically eliminated equivalent. Full-process cases independently
request carbon recycle, extents, stoichiometric changes, hydrogen feed,
outlet, fresh feed, product and inverse carbon flow. No calculations are
changed in the model and no private Bilt APIs are used.

Interpretation:

- Slow reduced coupled loop versus eliminated loop: investigate basic coupled planning.
- Fast reduced loop, slow process-carbon: investigate scope/matching in the larger graph.
- Slow changes or hydrogen/outlet after fast carbon/extent: investigate subsystem routing,
  tensor contraction or cross-boundary solving.
- Cold slow, warm fast: investigate compilation and route caching.
- Timeout: inspect repeated stack traces; no completed profile is available for that request.

All completed requests must match independently calculated values. The diagnostic
step records timeouts explicitly; it is not a replacement for the ordinary
pytest suite, which still fails CI on errors or timeout. There are no performance
assertions based on machine-dependent timing. Do not treat a timeout as proof of
a particular bottleneck without inspecting the traces.
