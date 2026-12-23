# EPL/OUP template and references — 11 November 2026

Use the **unmodified OUP General Template class v1.5, 14 July 2026** staged here.
The EPL author-guidelines page links the OUP General Template, despite its link
text mentioning RASTI. No historical epl2 or REVTeX class is used.

```tex
\documentclass[unnumsec,webpdf,contemporary,large]{oup-authoring-template}
\setcitestyle{numbers,round}
\newcommand{\societylogo}{}
% Use \title[Short title]{Full title}, as in the supplied template.
...
\bibliographystyle{oup-epl-unsrt}
\bibliography{references}
```

The official supported-journals spreadsheet currently has no EPL/Europhysics
row. Therefore contemporary/large is the linked general template's default,
not a claimed EPL-specific option inferred from an absent row. It uses normal
supplied page dimensions, font sizes and two columns.

## Official sources and version selection

- EPL author guidelines: https://academic.oup.com/epl/pages/author-guidelines
  (access through Author Guidelines on https://academic.oup.com/epl if direct
  access fails). Says seven typeset pages includes everything; numbered
  references in appearance order, parentheses; Oxford SCIMED; article titles
  appear in the linked SCIMED checklist example.
- Exact template linked at guidelines link 32:
  https://www.overleaf.com/latex/templates/oup-general-template/ybpypwncdxyb
  The public source is the 2026 OUP General Template. Open-as-template requires
  login; attempted public ZIP endpoints returned 404/403. Saved page HTML.
- OUP's author preparation page links the same General Template, CTAN and a
  direct download:
  https://academic.oup.com/pages/for-authors/journals/preparing-and-submitting-your-manuscript
- OUP-maintained current package: https://ctan.org/pkg/oup-authoring-template
  downloaded via https://mirrors.ctan.org/macros/latex/contrib/oup-authoring-template.zip
  Saved `oup-current-ctan.zip`, original complete bundle in `current/`.
  Class v1.5 2026/07/14, copyright 2026, matches Overleaf source's current
  copyright and changelog. Class copied byte-for-byte to top level.
- OUP direct archive (also saved for provenance) is stale class v1.2 2025/11/17:
  https://static.primary.prod.gcms.the-infra.com/static/site/journals/document/oup-authoring-template.zip?node=4c3c87f7779f35b71ae8
  Saved `oup-general-template.zip`, original in `official/`. **Do not use it**.
- Supported-journal list:
  https://static.primary.prod.gcms.the-infra.com/static/site/journals/document/OUP_LaTeX_supported_jnls.xlsx?node=bc6b6c99a53a8b765b76
- EPL-linked Oxford SCIMED numbered checklist (Sept 2024):
  https://static.primary.prod.gcms.the-infra.com/static/site/journals/document/mini-style-checklist-oxford-scimed-numbered.docx?node=a9eac43b0ca5a1e06116
  Saved `oxford-scimed-numbered.docx`.

Hashes are in SHA256SUMS.txt. OUP bundle retains its original manifest, README,
class/source copyright and LPPL 1.3-or-later notices. Overleaf gallery separately
labels its template CC BY 4.0; no attempt is made to replace embedded file
licences. The bundled BST has the original standard BibTeX permissive copying
notice requiring modified styles to be renamed; this has been followed.

## Why the renamed bibliography style is needed

Bundled `oup-plain.bst` prints titles, but sorts alphabetically, uses full given
names, puts article years last, and omits DOI. It does not implement EPL's full
SCIMED instructions. `oup-epl-unsrt.bst` is an explicitly local derivative,
not an official OUP-issued EPL BST. `adapt_bst.py` reproducibly creates it from
the preserved current original. `oup-epl-unsrt.diff` records exact changes:

- Remove SORT to retain first citation order.
- Surname and unpunctuated initials; first three followed by et al. when four
  or more names are present.
- Preserve article titles, protected letters and title case handling.
- Article: Authors. Title. Journal year;volume:pages. DOI URL.
- Elide simple numerical page spans; preserve article numbers with leading zero.
- Book: Authors. Title, edition. City: Publisher, year. DOI when present.
- Add DOI and URL to recognised fields. Unused entry types retain original
  generic OUP handling; broad library web records are not certified SCIMED.

The unmodified v1.5 class has a consequential `numbered`-option defect: it sets
`\@numbibfalse`, and its custom `\NAT@force@numbers` then disables numerical
labels for plain numeric BibTeX entries, producing blank citations and labels.
The current sample removed the option as superfluous. Omit it and set
`\setcitestyle{numbers,round}`; verified rendered citations and labels are
visible. Also use the template's short-title argument: the bare title command
calls undefined `\authormark` in this class version. No class changes were made.

## Validation and local compilation

`bash build-minimal.sh` runs pdflatex, BibTeX, pdflatex twice. The one-page
`minimal.pdf` contains all 13 then-current main-paper reference keys plus the
Liu–Nocedal algorithm reference. Rendered output was visually inspected and
extracted using MuPDF. Parenthetical numbered citations, numerical labels,
article titles, initials, et al., DOI, page elision and book edition appear.
BibTeX reported no warnings/errors. There are no unresolved citations in the
final minimal build. The class reports unused global options despite processing
them; this is an upstream warning, not failure. Its small copyright symbol uses
an embedded generated Type 3 font on this minimal TeX installation; other text
is Type 1. All fonts are embedded; no class/font-size/margin changes were made.

Four Ubuntu Noble TeX Live packages were downloaded and extracted locally,
without installation or system mutation: texlive-latex-extra,
texlive-latex-recommended, texlive-pictures, texlive-science, all
2023.20240207-1. Ubuntu archive URLs/package identities are recorded by the
`.deb` names; original notices are in `notices/`. These standard dependencies
are available normally on Overleaf. The compact `runtime/` includes only files
recorded as used by the successful minimal compile, with USED_FILES.txt.
`rsfs-fonts/` exactly copies pre-existing snapshot font support, retaining its
source notices. Full staging trees and archives need not be in the Overleaf ZIP.
`cm-super-minimal` was additionally downloaded as a potential scalable-symbol
font resource, but was not used or required for the validated output.

Local full-tree environment (absolute paths work from any working directory):

```
TEXMFDBS=<template_bibliography>/texlive-support/usr/share/texlive/texmf-dist:
TEXINPUTS=.:!!<same>/tex/latex//:!!<same>/tex/generic//:
TFMFONTS=<template_bibliography>/rsfs-fonts/tfm:
T1FONTS=<template_bibliography>/rsfs-fonts/type1:
TEXFONTMAPS=<template_bibliography>/rsfs-fonts/map:
```

The compact runtime can replace `<same>` after `mktexlsr runtime`. Keep the
trailing colon to retain default TeX paths. Load `\pdfmapfile{+rsfs.map}` when
using the staged rsfs font support. Production metadata commands, even empty,
should be declared as in the supplied example.

## Bibliographic metadata

See METADATA_AUDIT.md and saved publisher-deposited Crossref JSON records under
metadata/. Every source-library entry already had a title. Preserve keys.
Article titles in the revised Letter are confirmed using publisher DOI records
or publisher pages. Supplied full title of Aubry–Le Daeron is correct even
though Crossref omits its subtitle. Added only the verified book DOI and arXiv
identifier required to render that preprint's identity. Historical Frenkel and
unused policy/web entries remain explicit audit limitations.
