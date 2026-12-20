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
