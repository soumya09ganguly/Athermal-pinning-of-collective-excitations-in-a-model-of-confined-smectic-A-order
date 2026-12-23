from pathlib import Path
p=Path(__file__).parent
b=(p/'oup-plain.original.bst').read_text()
b=b.replace('    author\n','    author\n    doi\n    url\n')
start=b.index('FUNCTION {format.names}')
end=b.index('FUNCTION {format.authors}',start)
b=b[:start]+'''FUNCTION {format.names}
{ 's :=
  #1 'nameptr :=
  s num.names$ 'numnames :=
  numnames #3 > { #3 } { numnames } if$ 'namesleft :=
  ""
    { namesleft #0 > }
    { s nameptr "{vv~}{ll}{ jj}{ f{}}" format.name$ 't :=
      nameptr #1 > { ", " * } 'skip$ if$
      t *
      nameptr #1 + 'nameptr :=
      namesleft #1 - 'namesleft :=
    }
  while$
  numnames #3 > { " et~al." * } 'skip$ if$
}

'''+b[end:]
# Elide page spans without changing the editable BibTeX metadata.
b=b.replace('FUNCTION {article}', r'''STRINGS { page.first page.last page.rest }
INTEGERS { page.prefix page.keep page.nfirst page.nlast }
FUNCTION {format.scimed.pages}
{ pages empty$ { "" }
  { pages 'page.rest :=
    "" 'page.first :=
    { page.rest empty$ not
      page.rest #1 #1 substring$ "-" = not and }
    { page.first page.rest #1 #1 substring$ * 'page.first :=
      page.rest #2 global.max$ substring$ 'page.rest := }
    while$
    page.rest empty$ { pages }
    { { page.rest #1 #1 substring$ "-" = }
      { page.rest #2 global.max$ substring$ 'page.rest := }
      while$
      page.rest 'page.last :=
      page.first text.length$ 'page.nfirst :=
      page.last text.length$ 'page.nlast :=
      #0 'page.prefix :=
      page.nfirst page.nlast =
      { { page.prefix page.nlast #1 - <
          page.first page.prefix #1 + #1 substring$
          page.last page.prefix #1 + #1 substring$ = and }
        { page.prefix #1 + 'page.prefix := }
        while$
        page.nlast page.prefix - 'page.keep :=
        page.keep #1 = page.nlast #1 > and
        { page.last page.nlast #1 - #1 substring$ "1" =
          { page.prefix #1 - 'page.prefix := }
          'skip$ if$
        } 'skip$ if$
      } 'skip$ if$
      page.first "--" *
      page.last page.prefix #1 + global.max$ substring$ *
    } if$
  } if$
}

FUNCTION {article}''')
start=b.index('FUNCTION {article}')
end=b.index('FUNCTION {book}',start)
b=b[:start]+'''FUNCTION {article}
{ output.bibitem
  format.authors "author" output.check
  new.block
  format.title "title" output.check
  new.block
  journal emphasize " " * year *
  volume empty$
    'skip$
    { ";" * volume * }
  if$
  pages empty$
    'skip$
    { ":" * format.scimed.pages * }
  if$
  "journal/year" output.check
  new.block
  doi empty$
    'skip$
    { "\\url{https://doi.org/" doi * "}" * output }
  if$
  new.block
  note output
  fin.entry
}

'''+b[end:]
start=b.index('FUNCTION {book}')
end=b.index('FUNCTION {booklet}',start)
b=b[:start]+r'''FUNCTION {book}
{ output.bibitem
  format.authors "author" output.check
  new.block
  format.btitle "title" output.check
  edition empty$ 'skip$
    { edition "2" = { "2nd edn" }
      { edition "3" = { "3rd edn" } { edition "th edn" * } if$ } if$
      output } if$
  new.block
  address empty$ { publisher }
    { address ": " * publisher * } if$
  ", " * year * "publisher/year" output.check
  new.block
  doi empty$ 'skip$ { "\url{https://doi.org/" doi * "}" * output } if$
  new.block
  note output
  fin.entry
}

'''+b[end:]
b=b.replace('\nSORT\n','\n% SORT omitted: EPL numbers references in citation order.\n')
(p.parent/'oup-epl-unsrt.bst').write_text('''% Local derivative 2026-11-11 of OUP General Template v1.5 oup-plain.bst.
% Renamed per original copyright conditions (preserved below).
% Modifications: citation order, SCIMED author initials and first-three et al.,
% article year;volume:pages and DOI. Article title output preserved.
% Exact functional changes reproducible with adapt_bst.py; see TEMPLATE_NOTES.md.
'''+b)
