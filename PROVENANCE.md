# Model provenance and redistribution

Checked 2026-12-25. This file distinguishes the PTM parameter cards, the
BSIM-CMG Verilog-A implementation, and the license for the project itself.

## PTM-MG 7nm HP NFET card

The upstream source is the PTM-MG 7nm high-performance NFET HSPICE card:

- Original URL:
  http://ptm.asu.edu/modelcard/PTM-MG/modelfiles/hp/7nfet.pm
- Retrieved archived copy:
  https://web.archive.org/web/20121115015627id_/http://ptm.asu.edu/modelcard/PTM-MG/modelfiles/hp/7nfet.pm
- Upstream SHA-256:
  `9f241a14b561b3361a669e3d247dcbf037d9d5753e23444407d0ad902baa9aef`

The live `ptm.asu.edu` host did not respond during this check. The archived
card matches the original project card byte-for-byte after reversing the model
selector edit described below.

### Exact project modifications

All three cards begin with the same upstream file. The patches in
`model_patches/` are applied to that file by `prepare_models.py`.

- `7nfet_va.pm`: replace `.model nfet nmos level = 72` with
  `.model nfet bsimcmg_va`. No electrical parameter changes.
- `nanosheet_classical.pm`: the same selector edit; `geomod=1` to `0`;
  `rdsmod=1` to `0`; `cgeomod=2` to `0`; `eot=6.2e-10` to `1.5e-9`;
  `tfin=6.5e-9` to `5e-9`; `toxp=1.15e-9` to `1.5e-9`;
  `nbody=1e22` to `1e21`; `phig=4.4243` to `4.07`; and
  `hfin=1.8e-8` to `1e-6`.
- `nanosheet_qm.pm`: all classical changes plus `qmfactor=0` to `1`,
  `qmtceniv=0` to `1`, and `qmtcencv=0` to `1`.

The generated files must have these SHA-256 values:

| Generated card | SHA-256 |
|---|---|
| `7nfet_va.pm` | `1680d6a46720996d2869bd01e0bfbec35eee0511d48a379e287dab1b94072aa4` |
| `nanosheet_classical.pm` | `83ae8e47c8c2e95d201abd352b3e8a97a369eaafa3fecf08953f9404425d06fb` |
| `nanosheet_qm.pm` | `b52c5291be19e8ae2e6b212c70ca222130d7f4f8aca346b0530d31e1b41a4e25` |

The inherited card line `version=105.03` is PTM metadata. It does not identify
the Verilog-A implementation version. ngspice-47 reports `version`, `alphaii`,
and several other inherited parameters as unrecognized by the loaded OSDI
model. The completed extraction does not establish that every ignored parameter
is harmless outside the recorded C-V sweep.

### PTM redistribution conclusion

The retrieved official card has a title but no copyright or redistribution
license statement. The archived official homepage at
https://web.archive.org/web/20230619090003id_/https://ptm.asu.edu/
was also checked. No explicit permission to redistribute the full card was
verified from these sources or from searches for official PTM licensing terms.
Public availability and citation requests are not treated as redistribution
permission.

The current tree therefore uses fetch instructions and parameter patches. The
full cards were removed from this tree without deleting the original research.
Commit `7b2b0ea46389eed3a1a8b749f9e60f62c3549165` preserves them in Git history.

This leaves a real publication blocker for the old history. Permission to
redistribute the full PTM card is still unverified, and publishing the existing
Git history would publish the full cards in that commit. The patch-based current
tree alone does not clear public release of the old history.

The old repository and its history therefore remain private. A public release
uses a new root commit containing only the reviewed patch-based tree. It has no
parent and carries none of the old Git objects.

## BSIM-CMG Verilog-A implementation

The original README records OpenVAF 23.5.0 and a `bsimcmg.va` source from a
local VA-Models checkout. That checkout no longer exists. The surviving OSDI
contains `CRYOMOD`, which excludes Berkeley release 111.0.0 and matches the
111.2.1 source family.

The matching VA-Models source is `code/bsimcmg/vacode`, based on BSIM-CMG
111.2.1:

- VA-Models pinned revision:
  https://github.com/dwarning/VA-Models/commit/1eaf90553d8b30cd584e33e987de6f0e4d13d73e
- Source directory:
  https://github.com/dwarning/VA-Models/tree/1eaf90553d8b30cd584e33e987de6f0e4d13d73e/code/bsimcmg/vacode
- Fresh-build archive:
  https://github.com/dwarning/VA-Models/archive/1eaf90553d8b30cd584e33e987de6f0e4d13d73e.tar.gz
- Archive SHA-256:
  `fd7a55ce954ae80b1630aca92f3f0e1fcafa7ac4b1201476cf6274af1a554c51`
- VA-Models changelog:
  https://github.com/dwarning/VA-Models/blob/1eaf90553d8b30cd584e33e987de6f0e4d13d73e/code/bsimcmg/vacode/Changelog

The VA-Models changelog records Xyce parameter attributes, Xyce
`initial_instance` handling, an analog `lexp` function, and local
`disciplines.vams` and `constants.vams` includes. No additional project edit to
the Verilog-A source is recorded. The project used the module name
`bsimcmg_va` and changed the PTM HSPICE model selector to bind to that module.

The Berkeley source behind this variant is BSIM-CMG 111.2.1:

- Official model index:
  https://bsim.berkeley.edu/models/bsimcmg/
- Official 111.2.1 archive:
  https://www.bsim.berkeley.edu/BSIMCMG/BSIM-CMG_111.2.1_06062022.tar.gz
- Official archive SHA-256:
  `39f9ab340b24e51d56488b64b5d689314e0583d111a7c1c297ca0db2e013e266`

The surviving original OSDI has SHA-256
`4ff86057862a51e555640535031fa7b39dff0877b3511e09a18d249751df179a`.
Two fresh OpenVAF 23.5.0 builds of the pinned source differed in their symbol
tables but became byte-identical after stripping symbols. They had different
section layout from the surviving original, so the full binary hashes did not
match. A single-point Cgg check with the rebuilt and original libraries both
gave `imag(i(vg)) = -4.35683e-09` for the classical card at Vg = 0.7 V.

This identifies the implementation and provides a tested fresh-build pin. It
does not prove the exact revision of the missing original VA-Models checkout.
The committed artifact reproduction uses the surviving original OSDI and its
recorded hash.

### BSIM redistribution conclusion

The pinned VA-Models directory carries `LICENSE.txt` with Educational Community
License 2.0:

- Pinned license:
  https://github.com/dwarning/VA-Models/blob/1eaf90553d8b30cd584e33e987de6f0e4d13d73e/code/bsimcmg/vacode/LICENSE.txt
- License text:
  https://opensource.org/license/ecl-2-0

ECL-2.0 section 4 permits source and object redistribution, with or without
modification, provided recipients receive the license, modified files carry
change notices, upstream notices are retained, and applicable NOTICE content is
included.

Berkeley's official Agreement for Use of BSIM also explicitly grants the right
to modify, copy, and redistribute software and documentation internally and
externally:

- https://www.bsim.berkeley.edu/agreement-for-bsim-use/

That agreement prohibits charging for the University of California code itself,
requires acknowledgment of the University of California in product
documentation, and requires the copyright notice, disclaimer, and conditions in
source and binary redistributions.

This repository distributes neither the VA-Models source nor a compiled OSDI.
Users fetch and build those inputs locally. Any future source or binary
redistribution must satisfy the upstream license and notice conditions.

## Project license

The project uses MITNC-1.1 in `LICENSE`, matching Ian George's established
`qmc-rdma` license. It applies to Ian's original code, circuits, documentation,
and parameter patches to the extent he can license them. It does not grant
rights over PTM-MG, BSIM-CMG, VA-Models, OpenVAF, or ngspice.

The unresolved PTM permission question above remains separate from the choice
of project license.
