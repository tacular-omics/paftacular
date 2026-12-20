# Changelog

## [Unreleased]

## [2.2.1] (2026-12-19)

### Documentation

- Clarify how rounded Unimod masses affect the difference between `comp()` and
  `get_mass()` for monoisotopic and average masses. The average-mass gap also comes from
  Unimod using different atomic weights than tacular, not from rounding alone. The bound for
  each convention and its test were contributed by hunkyukang (#103).

### Changed

- `PafAnnotation.comp()` now caches sequence compositions to speed up repeated calculations.
  Each call still returns a fresh `Counter`. Results and the public API are unchanged.
  Contributed by hunkyukang (#102).

### Fixed

- The `PaftacularError` that `PafAnnotation.mz()` raises for a non-positive m/z blamed neutral
  losses in every case, including annotations that have none. It now names only what took the
  mass away: the neutral losses, an isotope shift below the monoisotope, removed adduct carriers
  (`[M-2H]`), or the protons a negative charge removes. A gained loss, an isotope shift above the
  monoisotope or an added adduct is never named. No computed value changes.

## [2.2.0] (2026-11-16)

### Documentation

- Add executable parsing examples for all seven side-chain and satellite ion series.

### Changed

- **Breaking:** `resolve()` and `PafAnnotation.resolve()` now raise `TypeError` for an
  `analytes` that is neither a `str` nor a `Mapping`, and for a first argument that is not a
  `PafAnnotation`. Two calls that used to work do not any more.

- An `analytes` that is indexed by the analyte reference but is not a `Mapping` used to be
  accepted, because the reference was only ever used to subscript it. So
  `resolve(parse("b2"), ["x", "PEPTIDE"])` took the default reference 1, resolved against
  `"PEPTIDE"` and gave the resolved sequence `PE`. A list, a tuple and a `pandas.Series` now
  raise `TypeError` instead. Pass a `Mapping[int, str]` keyed by the mzPAF analyte reference,
  which is `{1: "PEPTIDE"}` for that example.

- The exception class changed for `bytes`. `resolve(parse("b2"), b"PEPTIDE")` used to raise
  `PaftacularError`, which is a `ValueError`, so `except ValueError` and `except PaftacularError`
  both caught it. It now raises `TypeError`, which neither of them catches.

- `resolve()` and `PafAnnotation.resolve()` now cache the parse of the analyte (at most 256
  distinct analyte strings, least recently used dropped first), so resolving every annotation of
  a spectrum against one analyte parses it once instead of once per annotation. Results,
  warnings and errors are unchanged.

### Fixed

- Interchange errors name the rejected schema version or ion type and the supported values.

- `PafAnnotation.formula()` now raises `PaftacularError` when every count in the composition is
  negative, instead of writing the formula of the opposite, positive composition. Each count
  went through `abs()`, so a pure loss such as `f{H2O}-H2O-H2O` (composition `H-2O-1`) named
  `H2O`, a molecule it does not contain. `proforma_formula()` still writes the signed counts
  (`H-2O-1`, `C-4H-6O-5`), and `comp()` and `get_mass()` are unchanged.

- `PafAnnotation.mz()` now raises `PaftacularError` when the computed m/z is not greater than
  zero, for example when a neutral loss removes more mass than the ion contains
  (`IY-[Hex]`) or an ion of no atoms loses its remaining mass (`f{H2O}-H2O`). It used to return
  a negative value that cannot be matched against a spectrum. `get_mass()` and `comp()` are
  unchanged, so they still report the negative mass and the signed counts.

- Interchange type errors now name the top-level annotation field that failed,
  matching the context already provided for ion and modifier fields.

- The `ImportError` raised when `pysmiles` is missing now names the extra and the command
  that installs it (`pip install paftacular[smiles]`) rather than `pip install pysmiles`,
  which matches the four other optional-dependency messages.

## [2.1.0] (2026-11-06)

### Changed

- `smiles` and `all` extras: `pysmiles>=1.1.2` (was `>=2.0.1`). Every release back to 1.0.0
  passes the suite, but 1.0.0 through 1.1.1 declare `networkx~=2.0` and would pull a user's
  networkx back to 2.x. 1.1.2 is the first release with an unbounded networkx.
- `mcp` and `all` extras: `mcp>=2.0.0,<3` (was `>=2.1.1,<3`). The server imports and serves
  on 2.0.0, verified over a real stdio subprocess with raw JSON-RPC. Only the test that drives
  the SDK's own client needs the unified client transport API from 2.1.0, and it is now gated
  on the installed SDK version, so the floor states what the package needs rather than what the
  test harness needs.
- `mcp` and `all` extras: `pydantic>=2.12,<3` is now declared. The MCP subpackage has always
  imported pydantic at module level and never declared it. It only arrived transitively
  through mcp. Nothing installable resolves differently today, because mcp 2.0.0 already
  requires `pydantic>=2.12.0` and masks this floor. The declaration binds over the package's
  lifetime instead: the `mcp>=2.0.0,<3` cap admits any mcp 2.x, and a release in that range
  may lower its own pydantic floor, at which point paftacular's floor is the one that holds.

### Fixed

- `resolve()` no longer claims an analyte's unlocalized modification on every fragment.
  peptacular's `slice` carries an analyte-level modification into every slice, which is right
  for a sequence slice, so paftacular asserted the modification on fragments that may not
  carry it and published one theoretical m/z as if it were certain. The error was the whole
  modification mass, on every fragment of a modified analyte:
  `resolve(parse("b2^1"), "[Phospho]?PEPTIDE/2").mz()` returned 307.068964 and now returns
  227.102633, lower by the 79.966331 Da phospho mass, and the same ion as y2 returned
  343.053708 and now returns 263.087377. The resolved sequence drops the modification too, and
  `resolve()` warns that the mass excludes it. A labile modification is now dropped from the
  resolved sequence as well, where it was spurious text only, because the mass path already
  excluded it. A precursor keeps both. An embedded sequence is still used as written, so
  `b2{[Phospho]?PE}` counts its own modification.

## [2.0.2] (2026-10-26)

### Changed

- Updated development and test dependencies. No changes to the library.
- **Correction (2026-11-02):** the line above is wrong. 2.0.2 also changed
  `src/paftacular/comps/base.py`. `ScalableComposition.count` moved from a runtime
  annotation to a read-only property declared only for type checkers, so the mixin no
  longer carries a `count` annotation at runtime. No behaviour changed, verified against
  both published versions: `dataclasses.fields()` is identical for `NeutralLoss`,
  `IsotopeSpecification` and `Adduct` in 2.0.1 and 2.0.2, as are construction, `count`,
  `serialize()` and `composition`. `tests/test_dataclass_defaults.py` was added in the same
  release and guards the shape where a real `property` on a mixin is picked up as a
  dataclass field default.

## [2.0.1] (2026-10-08)

#### Fixed

- Electron adducts (`[M-e]`, `[M+2e]^2`) parse, with the electron mass and no atoms
  (`[M+2e]^2` is the 2- ion; see the adduct charge rule below).
- Adduct charges must match the charge state (mzPAF 4.7: `[M+2Na]` MUST be followed by `^2`).
  `y3{PEK}[M+2Na]` used to give a 1+ ion at m/z 418.18 and `y3{PEK}[M+H]^2` m/z 186.60
  instead of 187.108; both now raise `PafParseError`. The check runs when every carrier has a
  known charge (`Adduct.charge`), for parsing and construction alike, and replaces the
  electron-only check. An unsigned charge takes the carriers' sign (4.8: no minus sign), so
  `[M-2H]^2` and `[M+2e]^2` are 2- ions; an explicit `^-n` must agree, so `[M+H]^-1` raises.
  `to_mzpaf` raises for a peptacular carrier whose declared charge disagrees (`Na:z+2`).
  Neutrals inside the adduct (`H2O`, `NH3`, `CO2`) count as charge 0, so `[M+H-H2O]^3`
  raises too.
- When the adducts fix the sign, `serialize()` writes the charge without a minus sign, as
  section 4.8 requires: `[M-H]`, `[M-2H]^2`, `[M+2e]^2`. `^-n` remains only for a negative
  charge without adducts or with a carrier of unknown charge.
- Unimod names with nested brackets or colons (`Cation:Fe[III]`, `Dimethyl:2H(6)`) parse
  inside immonium modifications, neutral losses and reference ions. A bracketed atom token
  must now be a full isotope (`[13C]`), so `[2HPG]` is read as a name.
- Neutral-loss names accept every character the spec allows, with balanced brackets.
- Immonium ions accept J, O and U (`IJ`, `IO`, `IU`).
- d and w ions on a modified residue drop the modification with the side chain, as v ions
  already did, instead of raising. Thr da and wa keep it, since their remnant keeps the OH.
- Any Unimod entry name works as a neutral loss, composition changes such as `Met->Hse`
  included. Reference ions (`r[...]`) still reject composition changes.
- A zero isotope count is rejected. `y5+0i` used to parse and then vanish on serialization,
  and section 4.6 forbids an isotope component on the monoisotopic ion. `IsotopeSpecification`
  now requires `count`, so `IsotopeSpecification()`, `IsotopeSpecification(0)` and
  `make_*(isotopes=[0])` raise.

## [2.0.0] (2026-09-24)

**Breaking:** major release with removed and renamed APIs, keyword-only arguments, a new
`PaftacularError` hierarchy and changed masses; every rename and removal, with the
replacement, is in the
[migration guide](https://paftacular.readthedocs.io/en/latest/migration.html)
(`docs/migration.rst`).

#### Removed

- `parse_single` (use `parse`), `parse_batch` (use `list(iter_parse(...))`), `mzPAFParser`
  and `paftacular.parser.MZ_PAF_PARSER` (use the module functions).
- `mass()` on `PafAnnotation`, every ion component and every modifier (use `get_mass()`).
- `dict_composition()` (use `comp()`) and `as_dict()` on `PafAnnotation`, `NeutralLoss`,
  `IsotopeSpecification` and `Adduct` (use `to_dict()`).
- `mz(calculate_sequence=...)`. `mz()` now takes only `monoisotopic`.
- The `hill_order` argument of `composition_to_proforma_formula_string`, which had no effect.
- The class-level `_cache` dicts and `__new__` interning on ion components and modifiers.
- `AminoAcids` (top level and `paftacular.constants`). Use `tacular.AminoAcid`.
  `ImmoniumIon.amino_acid` is now a `tacular.AminoAcid`, and immonium ions still accept
  only the 20 standard codes.
- `INTERNAL_MASS_DIFFS` (top level and `paftacular.constants`) and
  `paftacular.constants.INTERNAL_SERIES_TO_DIFF` are now private. `make_internal(ion_type=)`
  applies the table.

#### Changed

- MCP `match_mz`: `tolerance_unit` is tacular's `ToleranceUnit`, `"da"` or `"ppm"`
  (default `"ppm"`). `"Th"` is now `"da"` (an absolute m/z difference) and is rejected.
  The MCP `response_schema_version` is 2.
- MCP `build_annotation` `charge` and `generate_fragments` `charges` accept any nonzero
  integer (negative for negative mode), like the library. They were positive only. Zero
  is rejected with a clear error. `mz_th` stays mass / |charge|.
- MCP tools reject unknown arguments at the top level (they were silently ignored), as
  they already did inside `request`. The input schemas now say `additionalProperties: false`.
- MCP `get_capabilities`: `ion_series` is renamed `ion_types` and `resolvable_series` is
  renamed `resolvable_ion_types` (plural lists, as in peptacular's MCP). Same values. No alias.
- `parse(s)` returns exactly one `PafAnnotation` and raises `PafParseError` for comma input
  or empty text. `parse_multi(s)` always returns a list.
- `get_mass(*, monoisotopic=True)` replaces `mass()`, matching tacular 2.0. Optional
  arguments are keyword-only on component constructors, the `make_*` factories, `comp`,
  `formula`, `proforma_formula`, `serialize`, `NeutralLoss.serialize`, `format_number`,
  `validate_integer` and `to_mzpaf`.
- `to_mzpaf(include_annotation=)` is renamed `include_sequence=`.
- `to_mzpaf(mass_error_type=)` is renamed `mass_error_unit=`.
- `PafAnnotation(...)` fields after `ion_type` are keyword-only.
- The mass or composition of a `?` or `_{...}` ion raises the new
  `PafUnsupportedCalculationError` (a `PaftacularError`) instead of `NotImplementedError`.
- Formula parsing accepts ASCII digits only. `ChemicalFormula("H²O").get_mass()` raises
  `PaftacularError`. The annotation grammar does too, so `y٢{DE}` raises `PafParseError`.
- An adduct or neutral-loss formula with a token that is not an element (`IK[M+Methyl]`,
  `y2{DE}[M+Methyl]`, `y2{DE}-Methyl`) raises `PafParseError` when parsed, not later in
  `get_mass()`.
- `IK[M+K]` parses as the K immonium ion with a K+ adduct, so `serialize()` round-trips.
  1.x read `M+K` as the immonium modification. `ImmoniumIon(modification=)` rejects adduct text.
- A negative-charge `to_dict()` keeps `schema_version` 1, and paftacular 1.4.0 `from_dict`
  rejects it.
- `mz()` raises `PaftacularError` for a peptide, internal or precursor ion without a sequence,
  instead of dividing the ion-type offset by the charge.
- New `PaftacularError(ValueError)` base class. `PafParseError`, `PafUnknownReferenceError`
  and every other error caused by user input use it, including errors from tacular and
  peptacular that 1.x let escape.
- Negative charge is allowed (`y2{DE}^-2`). `serialize()` writes `^-n`, and
  `serialize(signed_charge=False)` writes the magnitude only.
- `to_mzpaf` output, for peptacular 5 fragments: negative charge is kept, known neutral
  deltas use canonical names (`-NH3`, `+HCOOH`, `-HCONH2`), equal mass deltas are folded
  and rounded to 6 decimals, charge carriers are sorted, and a terminal modification on an
  immonium residue becomes the immonium modification (`IP[Acetyl]`) so the mass is kept.
  A global fixed modification is kept the same way (`<[Oxidation]@P>` gives `IP[Oxidation]`),
  and a global isotope label becomes isotope shifts (`<13C>` gives `IP+4i13C`). Internal ion
  offsets use canonical names too (`-NH3`, `-HCONH2`, not `-H3N`, `-CH3NO`). Labels match
  peptacular 5 `Fragment.to_mzpaf()`.
- Every ion-type offset (all peptide series, immonium, internal, precursor) is summed from
  exact element masses, not tacular's 6-decimal constants. Offset masses move by up to
  ~4e-7 Da (y by 3.2e-7, immonium by 3.8e-7).
- A named modification (Unimod, PSI-MOD, RESID, XLMOD, GNO) in an embedded or resolved
  sequence counts at its listed database mass (Oxidation 15.994915), the same rule as
  peptacular. Fragment and precursor ions, including neutral losses and isotope peaks,
  agree with peptacular 5 to 1e-9 Da.
  Composition is used only for modifications with no listed mass (formulas, glycans), and
  under a global isotope label (`<13C>`, `<15N>`) in both packages.
  A Unimod name used as a reference ion or loss (`r[Hex]`, `-[Hex]`) also uses the listed
  6-decimal mass. mzPAF reference-list entries (`r[TMT6plex]`, `r[iTRAQ4plex]`) keep their
  exact formula masses. `comp()` and `formula()` are unchanged, so for a named modification the mass summed
  from `comp()` can differ from `get_mass()` by up to ~1e-6 Da, because the listed mass is
  rounded. A modified sequence mass is about twice as fast after the first call.
- Monoisotopic charge uses tacular's CODATA `PROTON_MASS` for the default charge and for an
  `H` carrier, so `y2{DE}[M+H]` equals `y2{DE}` exactly (1.x charged `[M+H]` as H less an
  electron, 1.4e-8 Da lighter). An `H` carrier of the opposite sign (`[M+H]^-1`) is a hydride:
  an H atom plus an electron. The average charge is natural-abundance H less an electron.
  For average mass 1.x added the monoisotopic proton, 1.16e-4 Da per charge too light.

#### Fixed

- Labile modifications (`{Glycan:Hex}PEPTIDEK`) are lost on fragmentation, as ProForma
  defines them and peptacular computes them. Fragment ions no longer add their mass
  (`y7^2` of `{Glycan:Hex}PEPTIDEK` was 81 Da too heavy). Precursor ions keep it.
- A global isotope label (`<13C>`) in an embedded sequence now replaces its element in the
  ion offset and in formula deltas too, not only in the residues, like peptacular 5.
  `a2{<13C>RY}` has 14 13C, not 15 (1.x labelled the residues and left the offset C
  light, off by one label shift per offset atom for a, c, x, z, v, w, d, internal and
  precursor ions). Mass-only deltas, isotope shifts, added adducts and the positive charge
  proton stay unlabelled.
- A global fixed modification on the residue whose side chain a side-chain ion loses is
  handled like an explicit one. A v ion loses it with the side chain
  (`v3{<[Carbamidomethyl]@C>CFQ}` is 349.151, 1.x gave 406.172), and w and d ions raise
  `PaftacularError`.
- `to_mzpaf` counts an immonium ion's global isotope label on the final ion, after formula
  deltas and removed carrier atoms. `<15N>K` with `-NH3` gives `IK-NH3+i15N` (one 15N left),
  not `+2i15N`, and `<2H>P` at `^-1` gives `IP+6i2H^-1`.
- A negative charge on a labelled ion removes a labelled atom. Under `<2H>` the default
  negative charge and a `[M-H]` carrier remove a deuteron, so `b2{<2H>PE}^-1` is
  `C10[2H13]N2O4` with no negative H, as in peptacular 5.
- Requires `tacular>=2.0,<3`. The `peptacular`, `mcp` and `all` extras require
  `peptacular>=5.0,<6`.

#### Performance

- Parsing is about 2x faster (a leaner parser, with components shared by
  substring in bounded parser caches).
- `to_mzpaf(...).serialize()` is about 11x faster with the sequence embedded and about 4x
  faster without it (per-ion-type conversion plans, cached peptide ions and loss units).

## [1.4.0] (2026-09-23)

### Added

- `PafUnknownReferenceError`, raised when calculating an `r[...]` ion or a `-[...]` loss whose
  name is in neither the mzPAF reference list nor Unimod. It subclasses both `ValueError` and
  `KeyError` and carries the name in `name`.

### Changed

- Requires `tacular>=1.2,<2`, and the `peptacular`, `mcp` and `all` extras require
  `peptacular>=4.2,<5` (were `tacular>=1.1.0`, `peptacular>=3.1.2`).

Behaviour changes since 1.3.2 that callers can notice:

- `PafAnnotation.peptacular_ion_type` returns `pt.IonType.Z_RADICAL` for a `z` ion (was
  `pt.IonType.Z`), and `to_mzpaf` labels a peptacular `z` fragment as `z3-H` (was `z3`).
- `PeptideIon("d"|"v"|"w", n)` without a sequence returns the section 4.4.3 series
  composition (`C2H4N`, `C2H3NO2`, `C3H4O2`), so `mass()`, `composition` and `formula` differ
  from 1.3.2 (`C2H3N`, `C2H2NO`, `C3H3O`).
- `PeptideIon("da"|"db"|"wa"|"wb", n)` without a sequence still raises `ValueError` from
  `mass()`, `composition` and `formula`, now with "needs a sequence" in the message. With a
  sequence they return the residue-specific value.
- Unknown reference names in `r[...]`, `ReferenceIon` and `-[...]` losses raise
  `PafUnknownReferenceError` from `mass()`, `composition` and `formula`. It is a `ValueError`
  and still a `KeyError`, so `except KeyError` code written for 1.3.2 keeps working. The MCP
  server reports these as `unknown_reference` with the plain message.
  Unimod names that used to raise, such as `r[Hex]`, now resolve.
- `d` and `w` ions on a residue where the series is undefined (G, A, P; plain `d`/`w` on
  T or I; a modified residue n) raise `ValueError` when a sequence is given.
- The source distribution ships only `src/`, `tests/`, `docs/usage.rst` (the tests run its
  examples), `README.md`, `LICENSE`, `CHANGELOG.md`, `CITATION.cff` and `pyproject.toml`
  (about 95 KB, was about 800 KB). The specification PDF, logo, other docs, `uv.lock` and
  agent notes are no longer included. The unused `MANIFEST.in` is removed.
- `scripts/release_version.py sync --set X.Y.Z` also sets `date-released` in `CITATION.cff`.

### Fixed

- Bracketed neutral losses and gains accept reference molecule names containing `-` or `_`,
  such as `p-[TMT126-ETD]`, `a1+[TMTpro_zero]` and `y2-[sidechain_A]` (34 of the 71 mzPAF
  Appendix B names). They raised `PafParseError`. mzPAF 1.0.1 section 4.5 allows any reference
  molecule name as a loss and the section 6.2 grammar allows both characters; the section 6.1
  regex omits them. `r[...]` reference ions already accepted these names.
- Bracketed neutral losses and gains accept names with balanced parentheses, such as
  `y2-[HexNAc(2)]` and `p+[Hex(1)HexNAc(2)]`. They raised `PafParseError`. mzPAF 1.0.1
  section 4.4.7 uses `HexNAc(2)` and the section 6.2 grammar allows `(` and `)`. Formula and
  mass losses parse as before.
- `to_mzpaf` converts peptacular `d`, `v`, `da`, `db`, `wa` and `wb` fragments, including the
  residue-specific `d-valine`, `w-valine`, `da-threonine` and similar types. It raised
  "Cannot convert fragment" because peptacular also sets `AA_SPECIFIC_FWD`/`AA_SPECIFIC_BWD`
  on these series.
- `PeptideIon`, `InternalFragment`, `PrecursorIon` and `ReferenceIon` return a copy from
  `composition`. They returned tacular's cached `Counter`, so mutating the result changed
  every later mass and formula in the process.
- `z` ions now follow mzPAF 1.0.1 section 4.4.3 (the z-dot radical, sum + H2O - NH2).
  They were 1.007825 Da light. `peptacular_ion_type` maps `z` to `IonType.Z_RADICAL`, and
  `to_mzpaf` writes peptacular `z`, `z+H` and `c-H` fragments as `z3-H`, `z3+H` and `c3-H`
  (these used to raise or give the wrong mass).
- `d`, `v` and `w` side-chain ions now use the section 4.4.3 formulas (the other n-1
  residues plus the kept part of residue n). They were off by most of a residue.
  `da`/`db`/`wa`/`wb` apply to T and I only. `d` and `w` raise `ValueError` for G, A, P,
  for plain `d`/`w` on T or I, and for a modified residue n. `v` drops a modification on
  residue n with its side chain. Analyte resolution now supports these series.
- Reference names in `r[...]` and `-[...]` fall back to Unimod entry names (`r[Hex]`,
  `r[HexNAc(2)]`, `p-[Hex]`) as sections 4.4.7 and 4.5 allow. Unknown names raise
  `PafUnknownReferenceError`, a `ValueError` that is also a `KeyError`.
- Tests: every worked example in the mzPAF 1.0.1 specification is parsed and round-tripped,
  and 532 m/z values are checked against a frozen reference built with pyteomics
  (`tests/reference/`).
- Tests: Hypothesis property tests (`tests/test_properties.py`) for the serialise and parse
  round trip, mass and m/z across charge states, adducts and isotopes, and clean errors on
  invalid strings. `HYPOTHESIS_PROFILE=thorough` runs 5000 examples per property.

## [1.3.2] (2026-09-23)

### Fixed

- `mass()`, `mz()`, `comp()` and the formula methods now emit a `UserWarning` when an embedded
  sequence's residue count differs from the ion position (`y3{PEPTIDE}`, `m2:5{PEPTIDE}`).
  mzPAF 1.0.1 section 4.4.3 says it MUST NOT be shorter and SHOULD NOT be longer. The
  calculation is unchanged and still uses every residue.
- README: the MCP-with-SMILES install extra is `paftacular[mcp,smiles]`, not `peptacular[...]`.
- `docs/usage.rst`: the `make_internal(2, 5, sequence=...)` example now embeds the four-residue
  `EPTI` instead of `PEPTIDE`.
- CI: removed the redundant `windows-mcp` job (the `test` matrix already runs the full suite
  with all extras on Windows). Dependabot ignores major updates of the sibling packages
  `tacular` and `peptacular`, which stopped its uv job failing with "Expected lockfile to change!".

## [1.3.1] (2026-09-23)

- Capped sibling requirements below their next major version (`tacular>=1.1.0,<2`, `peptacular>=3.1.2,<5`). Verified against peptacular 4.0.0.
- Publish from GitHub Actions with PyPI trusted publishing (`publish.yml`);
  release metadata is checked against the tag.
- Keep `__version__` and `CITATION.cff` in sync with `scripts/release_version.py`
  (`just set-version X.Y.Z`).
- CI tests Python 3.12-3.14 on Linux plus macOS and Windows, the lowest direct
  dependency versions, and the built wheel.

## [1.3.0] (2026-09-04)

- Added an optional local MCP server with nine tools, four resources, and two analysis prompts
- Added peptide-context calculations, annotation construction, fragment-series generation, and candidate m/z matching through MCP
- Added typed MCP input and output schemas, scientific context labels, partial results, and bounded batches
- Added the `mcp` extra and `paftacular-mcp` command, with peptide support included and MCP included in `all`
- Added MCP protocol, isolated installation, and Windows connection checks

## [1.2.0] (2026-09-04)

### Correctness and maintenance

- Corrected embedded-sequence compositions, explicit-adduct electron accounting, isotope substitution, and SMILES isotope labels
- Preserved physical internal-fragment masses through conversion and serialization, documenting the difference from the specification's cleavage table
- Fixed counted charge-adduct conversion and retained precursor sequence context during peptacular conversion
- Fixed annotation boundaries around embedded ProForma, required complete component parsing, and rejected zero charge and invalid positions
- Preserved float precision in grammar-compatible numeric serialization
- Bounded the reference-ion cache and repaired pickle and copy reconstruction of cached components
- Added scientific regression cases, executable documentation examples, installation matrices, and a parser benchmark
- Gated publishing on repository checks and release-version verification
- Updated the bundled specification to the unmodified ratified mzPAF 1.0.1 document

### New APIs

- Added explicit analyte-context resolution for peptide, internal, and precursor annotations
- Added structured parse errors, lazy record parsing, and batch results that retain individual failures
- Added versioned dictionary/JSON interchange with strict structural validation and preservation of resolved context
- Kept the existing as_dict() representation and context-free mass behavior compatible

## [1.1.1] (2026-08-15)

- Added machine-readable citation metadata and publication guidance
- Linked the existing Zenodo concept DOI for version-independent citation
- Added complete PyPI project metadata, community guidelines, and third-party notices
- Expanded CI coverage across supported Python versions and publication artifacts
- Prepared the GitHub release for archival in Zenodo

## [1.1.0] (2026-07-09)

- Fixed `ImmoniumIon.mass()`/`.composition` reading the wrong tacular lookup key (the internal by-fragment shift, `0`) instead of the immonium-specific `-CO` shift, which had been masked by an equivalent bug in tacular<1.1.0
- Fixed `ImmoniumIon.composition` silently dropping atom-removing modifications (e.g. Deamidated, Dehydrated): it now keeps net-negative element totals (stripping only exact zeros) so `.composition`/`.formula` stay consistent with `.mass()`
- Fixed `InternalFragment` ignoring its own `nterm_ion_type`/`cterm_ion_type` fields; non-default backbone cleavage types (e.g. `ax`, `cz`) now use the correct tacular mass/composition shift instead of silently reusing the default `by` (`0` shift) value, and setting only one of the two fields now raises a clear error
- Isotope annotations now contribute to `mass()`/`comp()` instead of being silently ignored: a generic isotope (`+i`, `+2i`, `-i`) applies the 13C−12C shift per mzPAF §4.6, so generic `+i` and explicit `+i13C` agree and `comp()` no longer raises for generic isotopes; average isotopes (`+iA`) raise consistently on both `mass()` and `comp()`
- Rejected element-specified isotopes with no nucleon count (e.g. `+iN`), per mzPAF §4.6
- Chemical-formula ions (`f{...}`) now compute `mass()`/`mz()` treating the formula as the fully charged species per mzPAF §4.4.9 (an electron-mass correction per charge, not an added proton; adducts label the charge but add no mass), matching the spec's worked `f{...}` m/z examples
- Fixed count-prefixed neutral-loss formulas such as `-2H2O` collapsing to a bare mass loss with the formula dropped; they now parse as the intended multiple-formula loss
- Neutral losses and adducts now accept isotope-labeled atoms mixed with plain atoms (e.g. `-H2[18O1]`, `[M+[2H2]]`, `[M+[15N1]H4]`), per mzPAF §4.5/§4.7
- Mass-error values now accept an optional leading `+` sign (matching the mzPAF reference regex)
- Named compounds (`_{...}`) now allow spaces, matching the spec's own `_{Urocanic Acid}` example
- `parse()`/`parse_multi()` now split comma-separated annotations using the mzPAF Appendix A greedy-match strategy instead of a naive comma split, so commas inside bracketed reference/named-compound labels no longer break splitting
- Fixed catastrophic backtracking (ReDoS) in the annotation regex on long single-element runs
- Bumped the `tacular` dependency floor to `>=1.1.0`, which fixes a systematic error in tacular's own internal-fragment-ion offset table
- Bumped the optional `peptacular` dependency floor to `>=3.1.2`, which fixes upstream composition/mass consistency bugs (e.g. atom-removing modifications silently dropped from `comp()`)

## [1.0.0] (2026-03-17)

- Added `to_mzpaf()` function to convert `peptacular` Fragment objects to `PafAnnotation`
- Added optional `peptacular` integration for sequence-aware calculations and fragment conversion
- Improved mass calculation for immonium ions with modifications
- Added caching for serialization and parsing results

## [0.1.0] (2026-01-14)

- First release on PyPI.
