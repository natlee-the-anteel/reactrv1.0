# MCScanX parameters and version

REACTR pins MCScanX to upstream tag `v1.0.0`, commit
`80282092163088f1315e5bc9d45707771f30287d`. The installer downloads that
commit rather than the moving `master` branch.

The v1.0.0 source file `mcscan.cc` initializes the parameters as follows:
`MATCH_SIZE=5`, `GAP_PENALTY=-1`, `MAX_GAPS=25`, and
`E_VALUE=1e-5`. These are the REACTR defaults:

| Config key | MCScanX flag | Meaning | Default |
| --- | --- | --- | ---: |
| `s` | `-s` | Minimum number of genes required to call a collinear block | 5 |
| `g` | `-g` | Non-positive gap penalty used in the collinearity score | -1 |
| `m` | `-m` | Maximum gaps allowed in a block | 25 |
| `e` | `-e` | Alignment significance E-value threshold | 1e-5 |

The upstream README describes `-m` as defaulting to 20, but the pinned
v1.0.0 executable source initializes `MAX_GAPS` to 25. REACTR follows the
executable source for the pinned commit, not the inconsistent README prose.
The other three values agree with the documented defaults.

All four values are explicit in `config.yaml`. Startup validation rejects
missing keys, incorrect types, non-positive minimum block size, negative
maximum gap counts, and non-positive or non-finite E-values. The generated CLI arguments
are tested independently of the external binary.

Sources:
- [Pinned upstream MCScanX v1.0.0 README](https://github.com/wyp1125/MCScanX/blob/v1.0.0/README.rst)
- [Pinned upstream v1.0.0 executable source](https://github.com/wyp1125/MCScanX/blob/80282092163088f1315e5bc9d45707771f30287d/mcscan.cc)


## REACTR compatibility patch

REACTR builds the pinned upstream v1.0.0 commit above and applies one narrowly
scoped local safety patch to `dagchainer.cc`. Upstream `dag_main()` captures
the initial `score.size()`, calls `print_chains()` (which can compact that
vector after consuming overlapping chains), and then indexes the shortened
vector using the stale initial length while reversing the second coordinate.
On real study data this can trigger a C++ `std::vector<Score_t>` bounds
assertion in both within-species and cross-species MCScanX runs.

The patch checks for an empty score vector before accessing its last element
and iterates over the vector's current size after `print_chains()`. It does not
change BLAST inputs, matching, scoring, MCScanX parameters, or biological
selection criteria. The installer records the upstream commit and patch ID in
`preset/MCScanX.buildinfo`; an old cached binary without the matching marker
is rebuilt rather than reused.
