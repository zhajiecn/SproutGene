# Standalone Primer3 sequence Tm protocol v1

This is a general-purpose text interface to Primer3 `seqtm()`, usable without SproutGene, Python or Qt. The standalone executable and its linked Primer3 code are GPL-covered. This document does not claim that process separation exempts arbitrary combined software from its licences.

Engine version: `2.6.1+sgcli1`. Program: `bin/primer3_seqtm`. Exact machine-readable contract: `protocol_schema.json`.

Input consists of `KEY=VALUE` lines terminated by a line containing only `=`. All fourteen fields below are required for every record. Multiple records are independent; no parameters persist across records. Unknown, duplicate or missing fields are errors. LF and CRLF are accepted. A sequence contains 2..1048576 A/C/G/T bases; lowercase is normalized to uppercase. Request IDs contain 1..128 ASCII alphanumeric characters or `_`, `-`, `.` and `:`. Concentrations and correction factors must be finite and nonnegative; the annealing temperature may be any finite value. The nearest-neighbor threshold is an integer >=2. Protocol version must be 1.

```text
PROTOCOL_VERSION=1
REQUEST_ID=example-1
SEQUENCE=ACGTTGCAACGTTGCAACGT
MV_CONC=50
DV_CONC=1.5
DNTP_CONC=0.6
DNA_CONC=50
DMSO_CONC=0
DMSO_FACT=0.6
FORMAMIDE_CONC=0
ANNEALING_TEMP_C=-10
MAX_NN_LENGTH=60
TM_METHOD=santalucia
SALT_CORRECTIONS_METHOD=santalucia
=
```

Numeric locale is C. Concentration units are mM for monovalent/divalent salts and dNTP, nM for DNA, percent for DMSO, and mol/L for formamide. Temperature is Celsius. The annealing temperature retains Primer3's semantics; `-10` is not a recommended PCR annealing temperature. Tm and bound percentage are emitted with `%.17g` precision. `BOUND_UNIT=percent` accompanies an available `BOUND`. A missing/not-computed bound percentage is explicitly labelled and is not emitted as an artificial value.

Each completed input record returns one terminated output record. Success contains `PROGRAM`, `PROTOCOL_VERSION`, `ENGINE_VERSION`, `REQUEST_ID`, `STATUS=ok`, `TM_CELSIUS`, `SEQUENCE_LENGTH`, `MODEL=nearest_neighbor|long_sequence`, `MAX_NN_LENGTH`, `TM_METHOD`, `SALT_CORRECTIONS_METHOD` and `BOUND_STATUS=available|not_calculated`; `BOUND` exists only when available. `MODEL` describes the branch actually used by `seqtm`, including the length-based empirical fallback.

Errors contain `STATUS=error`, `ERROR_CODE` and an English `ERROR`, without a Tm. Unknown request IDs cannot be echoed unsafely: an invalid ID produces an empty output ID. A completed bad request does not poison subsequent records and does not itself cause a nonzero process exit; callers must validate `STATUS`. An unterminated final record or I/O failure emits an error when possible and exits 2. Argument misuse exits 2. Output is flushed after each record. Resource limits are 2 MiB and 32 lines per record; a caller must also enforce task timeout, output and process budgets.

`--about` and `--capabilities` emit a complete terminated metadata record with `PROGRAM=primer3_seqtm`, `PROTOCOL_VERSION=1`, `ENGINE_VERSION=2.6.1+sgcli1`, `UPSTREAM_VERSION=2.6.1` and `CAPABILITIES=seqtm_v1`. Capabilities additionally list supported parameters and resource limits. No opaque application objects, memory addresses, callbacks or shared-memory state are involved.

The other executables have their own upstream interfaces: `primer3_core` accepts ordinary Boulder-IO; `ntthal` accepts its documented CLI arguments. This protocol must not be used to parse `ntthal` output or assume all tools share one format.

The runtime manifest uses `schema_version=1`, `protocol_version=1`, `upstream_version=2.6.1`, `engine_version=2.6.1+sgcli1`, and executables `{design: bin/primer3_core, tm: bin/primer3_seqtm, structure: bin/ntthal}`. `files` is a sorted list of `{path, sha256, size_bytes}` for every delivered regular file except the manifest itself. `parameter_sha256` is SHA256 over UTF-8 lines `<relative POSIX path>\t<file SHA256>\n`, sorted by paths relative to `primer3_config`. `build_id` derives from exact source/patch/entry/build-script inputs, compiler identity and flags, not a mutable release label.
