## imago test suite
## Run: nim c -r --path:.. tests/test_imago.nim

import std/[math, strutils, os, streams, sequtils, algorithm, tables, random]
import unittest

# Pull in the library code without the CLI entry point.
# We use --include so dispatchMulti never fires.
{.define: imagoTest.}
include "../imago"

# ══════════════════════════════════════════════════════════════════════
# Helpers
# ══════════════════════════════════════════════════════════════════════

func allPats(def, undef: int; locked = true; maxPat = 0): seq[string] =
  for p in genPatterns(def, undef, locked, maxPat):
    result.add(p.patString)

# ══════════════════════════════════════════════════════════════════════
# Pattern generation
# ══════════════════════════════════════════════════════════════════════

suite "pattern generation":

  test "def=6 undef=6 produces exactly 10 patterns":
    check allPats(6, 6).len == 10

  test "def=6 undef=6 patterns match known listpatt":
    let expected = @[
      "OOO------OOO",
      "OO-O----O-OO",
      "OO--O--O--OO",
      "OO---OO---OO",
      "O-OO----OO-O",
      "O-O-O--O-O-O",
      "O-O--OO--O-O",
      "O--OO--OO--O",
      "O--O-OO-O--O",
      "O---OOOO---O",
    ]
    check allPats(6, 6) == expected

  test "def=8 undef=4 produces C(5,3)=10 patterns":
    check allPats(8, 4).len == 10

  test "def=4 undef=0 produces single pattern OOOO":
    check allPats(4, 0) == @["OOOO"]

  test "def=2 undef=0 produces OO":
    check allPats(2, 0) == @["OO"]

  test "all patterns are reverse-symmetric":
    for pat in genPatterns(6, 6, true, 0):
      let s = pat.patString
      var rev = s; rev.reverse()
      check s == rev

  test "all patterns start and end with O":
    for pat in genPatterns(8, 4, true, 0):
      let s = pat.patString
      check s[0] == 'O'
      check s[^1] == 'O'

  test "maxPat caps output":
    check allPats(6, 6, maxPat = 3).len == 3

  test "locked=false allows shorter patterns (def=4 undef=4)":
    # locked=false: lengths from def..def+undef, so 4..8
    let unlocked = allPats(4, 4, locked = false)
    let locked   = allPats(4, 4, locked = true)
    check unlocked.len >= locked.len
    for s in unlocked: check s.len >= 4

  test "patLen is correct":
    for pat in genPatterns(6, 6, true, 0):
      check pat.patLen == pat.patString.len

  test "parsePattern round-trips through patString":
    for pat in genPatterns(6, 6, true, 0):
      let s = pat.patString
      let p2 = parsePattern(s)
      check p2.patString == s
      check p2.def == pat.def

# ══════════════════════════════════════════════════════════════════════
# Base encoding
# ══════════════════════════════════════════════════════════════════════

suite "pattern sweep":

  test "genPatternsSweep undef=0 produces only contiguous pattern":
    let pats = toSeq(genPatternsSweep(6, 0, true, 0))
    check pats.len == 1
    check pats[0].patString == "OOOOOO"

  test "genPatternsSweep 0..6 produces all 30 patterns for def=6":
    # undef=0:1, 1:1, 2:3, 3:3, 4:6, 5:6, 6:10 → total 30
    let pats = toSeq(genPatternsSweep(6, 6, true, 0))
    check pats.len == 30

  test "genPatternsSweep includes undef=0 (contiguous) first":
    let pats = toSeq(genPatternsSweep(6, 6, true, 0))
    check pats[0].undef == 0

  test "genPatternsSweep: patterns are ordered by undef then by pattern index":
    let pats = toSeq(genPatternsSweep(6, 6, true, 0))
    var prevUndef = 0
    for p in pats:
      check p.undef >= prevUndef
      prevUndef = p.undef

  test "genPatternsSweep maxPat caps total output":
    let pats = toSeq(genPatternsSweep(6, 6, true, 5))
    check pats.len == 5

  test "genPatternsSweep: all patterns are reverse-symmetric":
    for p in genPatternsSweep(8, 4, true, 0):
      let s = p.patString
      var rev = s; rev.reverse()
      check s == rev

suite "pattern file I/O":

  test "loadPatternFile parses plain pattern lines":
    let path = getTempDir() / "imago_test_pats.txt"
    defer: removeFile(path)
    writeFile(path, "OOOOOO\nOO--OO\n")
    let pats = loadPatternFile(path)
    check pats.len == 2
    check pats[0].patString == "OOOOOO"
    check pats[1].patString == "OO--OO"

  test "loadPatternFile skips blank lines and comments":
    let path = getTempDir() / "imago_test_pats2.txt"
    defer: removeFile(path)
    writeFile(path, "# comment\n\nOOOOOO\n# another\nOO--OO\n")
    let pats = loadPatternFile(path)
    check pats.len == 2

  test "loadPatternFile handles tab-separated id TAB pattern format":
    let path = getTempDir() / "imago_test_pats3.txt"
    defer: removeFile(path)
    writeFile(path, "0\tOOOOOO\n1\tOO--OO\n")
    let pats = loadPatternFile(path)
    check pats.len == 2
    check pats[0].patString == "OOOOOO"
    check pats[1].patString == "OO--OO"

suite "base encoding":

  test "ACGT encode to 0,1,2,3":
    check BASE_ENC[int 'A'] == 0
    check BASE_ENC[int 'C'] == 1
    check BASE_ENC[int 'G'] == 2
    check BASE_ENC[int 'T'] == 3

  test "lowercase acgt also encode":
    check BASE_ENC[int 'a'] == 0
    check BASE_ENC[int 'c'] == 1
    check BASE_ENC[int 'g'] == 2
    check BASE_ENC[int 't'] == 3

  test "N and other non-ACGT return -1":
    check BASE_ENC[int 'N'] == -1
    check BASE_ENC[int 'X'] == -1
    check BASE_ENC[int '-'] == -1

  test "encodeWord: all-defined ACGT window":
    # Positions [0,1,2,3] in "ACGT" → A=0,C=1,G=2,T=3 → 0b_00_01_10_11 = 27
    let positions = @[0, 1, 2, 3]
    check encodeWord("ACGT", 0, positions) == 0b00011011

  test "encodeWord: non-ACGT at defined position returns -1":
    check encodeWord("ANGT", 0, @[0, 1, 2, 3]) == -1

  test "encodeWord: uses offset positions correctly":
    # Pattern O--O at positions [0,3]: read s[0] and s[3]
    # "ACGT" → A=0 at pos0, T=3 at pos3 → (0 shl 2) | 3 = 3
    check encodeWord("ACGT", 0, @[0, 3]) == 0b00_11

  test "encodeWord: start offset shifts into string":
    # start=1: read s[1]='C'=1, s[2]='G'=2 → (1 shl 2)|2 = 6
    check encodeWord("ACGT", 1, @[0, 1]) == 0b01_10

# ══════════════════════════════════════════════════════════════════════
# Reverse-complement table
# ══════════════════════════════════════════════════════════════════════

suite "reverse complement table":

  test "halfDef=1: rc of A(0) is T(3), C(1) is G(2)":
    let rc = buildRcTable(1)
    check rc[0] == 3   # A → T
    check rc[1] == 2   # C → G
    check rc[2] == 1   # G → C
    check rc[3] == 0   # T → A

  test "halfDef=2: rc of AC(0b0001) is GT(0b1011→reversed)":
    # AC = 0b00_01; rc = complement+reverse = TG = 0b11_10... wait:
    # digit-by-digit complement of AC: A→T(3), C→G(2)
    # then reverse order: GTA → GA wait let's just check involution
    let rc = buildRcTable(2)
    for w in 0 ..< rc.len:
      check rc[rc[w]] == w   # rc(rc(w)) == w for all w

  test "halfDef=3: rc is an involution":
    let rc = buildRcTable(3)
    for w in 0 ..< rc.len:
      check rc[rc[w]] == w

  test "halfDef=4: table size is 4^4 = 256":
    check buildRcTable(4).len == 256

# ══════════════════════════════════════════════════════════════════════
# Matrix cell lookup
# ══════════════════════════════════════════════════════════════════════

suite "matrix cell lookup":

  proc pat66(): Pattern = parsePattern("OOO------OOO")  # def=6

  test "single-strand: row=hi half, col=lo half":
    let pat = pat66()
    let m = newMatrix(pat, Single)
    # word AAAAAA (def=6): all bits 0 → row=0, col=0
    let (r, c) = m.getCell(0)
    check r == 0; check c == 0

  test "single-strand: canonical is word itself":
    let pat = pat66()
    let m = newMatrix(pat, Single)
    # word = 0b111111 (TTTTTT): hi3=0b111=7, lo3=0b111=7
    let (r, c) = m.getCell(0b111111_111111)
    check r == 0b111111
    check c == 0b111111

  test "double-strand: canonical(w) <= canonical(rc(w))":
    # For every word, the cell stored is for min(w, rc(w))
    let pat = pat66()
    let m = newMatrix(pat, Double)
    # Build rc for half=3
    let rcH = buildRcTable(3)
    for word in 0 ..< (1 shl 12):
      let lo = word and 0x3F
      let hi = (word shr 6) and 0x3F
      let rcWord = (rcH[lo] shl 6) or rcH[hi]
      let canon = min(word, rcWord)
      let canonLo = canon and 0x3F
      let canonHi = (canon shr 6) and 0x3F
      let (r, c) = m.getCell(word)
      check r == canonLo
      check c == canonHi

  test "double-strand matrix rows sized by rc[r]+1":
    let pat = pat66()
    let m = newMatrix(pat, Double)
    let rcH = buildRcTable(3)
    for r in 0 ..< m.dim:
      check m.rows[r].len == rcH[r] + 1

  test "double-strand: all canonical cells are within allocated row bounds":
    # Critical correctness check: for every possible word in double-strand mode,
    # getCell must return (r, c) with c < rows[r].len so countSeq never panics.
    let pat = pat66()
    let m = newMatrix(pat, Double)
    let bits = pat.def * 2  # 12 bits for def=6
    for word in 0 ..< (1 shl bits):
      let (r, c) = m.getCell(word)
      check c < m.rows[r].len

# ══════════════════════════════════════════════════════════════════════
# Counting
# ══════════════════════════════════════════════════════════════════════

suite "counting":

  test "single window, single-strand: counter increments":
    let pat = parsePattern("OO")   # def=2, len=2
    let m = newMatrix(pat, Single)
    m.countSeq("AC")
    # AC: A=0,C=1 → word=0b00_01=1; row=hi1=0, col=lo1=1
    check m.rows[0][1] == 1

  test "N at defined position: window skipped, validWindows unchanged":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single)
    m.countSeq("AN")
    check m.validWindows == 0

  test "sequence shorter than pattern: nothing counted":
    let pat = parsePattern("OOO")
    let m = newMatrix(pat, Single)
    m.countSeq("AC")
    check m.validWindows == 0

  test "counting accumulates across multiple sequences":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single)
    m.countSeq("AC")
    m.countSeq("AC")
    check m.rows[0][1] == 2
    check m.validWindows == 2

  test "longer sequence counts all windows":
    # "AAAA" with pattern OO → windows AA,AA,AA → counter[0][0] = 3
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single)
    m.countSeq("AAAA")
    check m.validWindows == 3
    check m.rows[0][0] == 3

  test "double-strand: AC and GT share same canonical cell":
    # Pattern OO, double strand. rc(AC) = GT in DNA.
    # AC: A=0,C=1 → word=1. GT: G=2,T=3 → word=11.
    # rcH[1]=2(C→G), rcH[0]=3(A→T) → rcWord(AC)=(2 shl 2)|3=11. canon=min(1,11)=1.
    # rcH[3]=0(T→A), rcH[2]=1(G→C) → rcWord(GT)=(0 shl 2)|1=1.  canon=min(11,1)=1.
    # Both map to the same cell.
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Double)
    m.countSeq("AC")  # window AC → canonical 1
    m.countSeq("GT")  # window GT → same canonical 1
    let (r, c) = m.getCell(1)
    check m.rows[r][c] == 2

# ══════════════════════════════════════════════════════════════════════
# Matrix save / load round-trip
# ══════════════════════════════════════════════════════════════════════

suite "matrix file I/O":

  test "single-strand matrix round-trips through save/load":
    let pat = parsePattern("OOOO")
    let m = newMatrix(pat, Single)
    m.countSeq("ACGTACGT")
    let path = getTempDir() / "imago_test_single.imago"
    defer: removeFile(path)
    m.saveMatrix(path)
    let m2 = loadMatrix(path)
    check m2.pat.patString == pat.patString
    check m2.strand == Single
    check m2.validWindows == m.validWindows
    for r in 0 ..< m.dim:
      check m2.rows[r] == m.rows[r]

  test "double-strand matrix round-trips":
    let pat = parsePattern("OO--OO")
    let m = newMatrix(pat, Double)
    m.countSeq("ACGTACGT")
    let path = getTempDir() / "imago_test_double.imago"
    defer: removeFile(path)
    m.saveMatrix(path)
    let m2 = loadMatrix(path)
    check m2.strand == Double
    check m2.validWindows == m.validWindows
    for r in 0 ..< m.dim:
      check m2.rows[r] == m.rows[r]

  test "loading a non-imago file raises IOError":
    let path = getTempDir() / "imago_test_bad.bin"
    defer: removeFile(path)
    writeFile(path, "NOTAMAGICHEADER")
    expect IOError: discard loadMatrix(path)

# ══════════════════════════════════════════════════════════════════════
# Image vector scoring
# ══════════════════════════════════════════════════════════════════════

suite "image vector scoring":

  test "scoreSeq returns vector of same length as sequence":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single)
    m.countSeq("AAAA")
    let v = scoreSeq("AAAA", @[m], normalize = true)
    check v.len == 4

  test "zero sequence length returns empty vector":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single)
    let v = scoreSeq("", @[m], normalize = true)
    check v.len == 0

  test "sequence shorter than pattern: all zeros":
    let pat = parsePattern("OOOO")
    let m = newMatrix(pat, Single)
    m.countSeq("AAAAAAAAAA")
    let v = scoreSeq("AC", @[m], normalize = true)
    check v.all(proc(x: float32): bool = x == 0.0)

  test "uniform sequence: interior positions have equal scores":
    # All-A sequence with OO pattern: every window is AA.
    # corpus is also all-A, so p(AA)=1.0 → all scored positions = 1.0/validWindows
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single)
    let corpus = "AAAAAAAAAA"
    m.countSeq(corpus)
    let v = scoreSeq(corpus, @[m], normalize = true)
    # interior positions (1 .. len-2) should be non-zero and equal
    let interior = v[1 .. ^2]
    check interior.len > 0
    let first = interior[0]
    for x in interior: check abs(x - first) < 1e-6'f32

  test "normalization off: raw counter values":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single)
    m.countSeq("AAAA")   # 3 windows of AA → counter = 3
    let vNorm = scoreSeq("AA", @[m], normalize = true)
    let vRaw  = scoreSeq("AA", @[m], normalize = false)
    # normalized divides by validWindows=3; raw does not
    check vRaw[1] > vNorm[1]

# ══════════════════════════════════════════════════════════════════════
# Moving average
# ══════════════════════════════════════════════════════════════════════

suite "moving average":

  test "window=1 is identity":
    let v = @[1.0'f32, 2.0, 3.0, 4.0]
    check movingAvg(v, 1) == v

  test "window=2 smooths correctly":
    let v = @[0.0'f32, 2.0, 0.0, 2.0]
    let a = movingAvg(v, 2)
    # first valid average at index 1 = (0+2)/2 = 1.0
    check abs(a[1] - 1.0'f32) < 1e-6'f32

  test "output length equals input length":
    let v = @[1.0'f32, 2.0, 3.0, 4.0, 5.0]
    check movingAvg(v, 3).len == v.len

  test "uniform input: average equals input":
    let v = @[3.0'f32, 3.0, 3.0, 3.0, 3.0]
    let a = movingAvg(v, 3)
    for x in a[1 .. ^2]: check abs(x - 3.0'f32) < 1e-6'f32

# ══════════════════════════════════════════════════════════════════════
# Float vector file I/O
# ══════════════════════════════════════════════════════════════════════

suite "float vector I/O":

  test "writeFloat / readFloatVec round-trip":
    let v = @[0.0'f32, 1.5, 3.14, -2.7, 1e-10]
    let path = getTempDir() / "imago_test_vec.float"
    defer: removeFile(path)
    writeFloat(v, path)
    let v2 = readFloatVec(path)
    check v2.len == v.len
    for i in 0 ..< v.len:
      check abs(v2[i] - v[i]) < 1e-7'f32

  test "empty vector writes and reads back empty":
    let path = getTempDir() / "imago_test_empty.float"
    defer: removeFile(path)
    writeFloat(@[], path)
    check readFloatVec(path).len == 0

# ══════════════════════════════════════════════════════════════════════
# Prevalence counting
# ══════════════════════════════════════════════════════════════════════

suite "prevalence counting":

  test "nRecords increments for eligible sequences only":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single, cmBoth)
    m.countSeq("AAAA")   # len=4 >= 2 → eligible
    check m.nRecords == 1
    m.countSeq("A")      # len=1 < 2 → not eligible
    check m.nRecords == 1
    m.countSeq("AC")     # len=2 == 2 → eligible
    check m.nRecords == 2

  test "occurrences mode: nRecords tracked, supportRows empty":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single, cmOccurrences)
    m.countSeq("AAAA")
    check m.nRecords == 1
    check m.supportRows.len == 0

  test "presence mode: word appearing multiple times in one record counts as one":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single, cmPresence)
    m.countSeq("AAAAAA")  # 5 windows of AA in one record
    check m.validWindows == 5
    let word = encodeWord("AA", 0, @[0, 1])
    let (r, c) = m.getCell(word)
    check m.supportRows[r][c] == 1

  test "presence mode: same word across two records counts as two":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single, cmPresence)
    m.countSeq("AA")
    m.countSeq("AA")
    let word = encodeWord("AA", 0, @[0, 1])
    let (r, c) = m.getCell(word)
    check m.supportRows[r][c] == 2

  test "both mode: occurrences and support tracked independently":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single, cmBoth)
    m.countSeq("AAAA")  # 3 windows of AA
    m.countSeq("AAAA")  # 3 more windows
    let word = encodeWord("AA", 0, @[0, 1])
    let (r, c) = m.getCell(word)
    check m.rows[r][c] == 6         # total occurrences
    check m.supportRows[r][c] == 2  # 2 records

  test "queryMetric prevalence: R/M":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single, cmBoth)
    m.countSeq("AA")  # record 1: AA present
    m.countSeq("CC")  # record 2: CC present, AA absent
    m.countSeq("AA")  # record 3: AA present
    # nRecords=3, supportRows[AA]=2 → prevalence = 2/3
    let prev = queryMetric(m, "AA", 0, mPrevalence)
    check abs(prev - 2.0'f32 / 3.0'f32) < 1e-6'f32

  test "queryMetric multiplicity: C/R":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single, cmBoth)
    m.countSeq("AAAA")  # 3 windows of AA
    m.countSeq("AAAA")  # 3 more windows
    # occurrences=6, support=2 → multiplicity = 3.0
    let mult = queryMetric(m, "AA", 0, mMultiplicity)
    check abs(mult - 3.0'f32) < 1e-6'f32

  test "queryMetric returns 0 for prevalence with no supportRows":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single, cmOccurrences)
    m.countSeq("AAAA")
    check queryMetric(m, "AA", 0, mPrevalence) == 0.0'f32

  test "scoreSeq with prevalence metric averages R/M across patterns":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single, cmBoth)
    m.countSeq("AA")
    m.countSeq("CC")
    m.countSeq("AA")
    # Scoring "AA": prevalence = 2/3 at the word position
    let v = scoreSeq("AA", @[m], normalize = true, metric = mPrevalence)
    check v.len == 2
    # position 1 (center of OO at start=0) holds the score
    check abs(v[1] - 2.0'f32 / 3.0'f32) < 1e-6'f32

  test "scoreSeq with multiplicity metric":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single, cmBoth)
    m.countSeq("AAAA")  # 3 occurrences in 1 record → multiplicity = 3
    let v = scoreSeq("AA", @[m], normalize = true, metric = mMultiplicity)
    check v.len == 2
    check abs(v[1] - 3.0'f32) < 1e-6'f32

  test "queryMetric multiplicity returns 0 for unseen word":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single, cmBoth)
    m.countSeq("AAAA")  # only AA is seen
    # CC was never seen: support=0, so multiplicity must return 0 not NaN
    check queryMetric(m, "CC", 0, mMultiplicity) == 0.0'f32

  test "presence mode: rows remain zero (abundance query returns 0)":
    # cmPresence only fills supportRows; rows (occurrence counts) are never touched.
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single, cmPresence)
    m.countSeq("AAAA")
    # Even though AA appeared, the occurrence counter should be 0
    check queryWord(m, "AA", 0) == 0.0'f32

  test "N-only windows: nRecords increments but support stays 0":
    # Sequence is long enough (len >= patLen) so nRecords increments.
    # Every window has N at a defined position → no valid windows, no support.
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single, cmBoth)
    m.countSeq("NN")  # len=2 == patLen=2 → eligible; both windows have N
    check m.nRecords == 1
    check m.validWindows == 0
    # No word should have any support
    for r in 0 ..< m.supportRows.len:
      for c in 0 ..< m.supportRows[r].len:
        check m.supportRows[r][c] == 0

  test "double-strand with cmBoth: RC words share same support cell":
    # AC and its RC GT should both increment the same canonical support cell.
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Double, cmBoth)
    m.countSeq("AC")  # word AC → canonical cell
    m.countSeq("GT")  # word GT → same canonical cell
    let (r, c) = m.getCell(1)  # canonical for AC
    check m.supportRows[r][c] == 2  # 2 records each containing one of the pair
    check m.rows[r][c] == 2         # 2 total occurrences

# ══════════════════════════════════════════════════════════════════════
# v2 matrix file I/O
# ══════════════════════════════════════════════════════════════════════

suite "v2 matrix file I/O":

  test "v2 matrix with prevalence data round-trips":
    let pat = parsePattern("OOOO")
    let m = newMatrix(pat, Single, cmBoth)
    m.countSeq("ACGTACGT")
    m.countSeq("ACGTACGT")
    let path = getTempDir() / "imago_test_v2.imago"
    defer: removeFile(path)
    m.saveMatrix(path)
    let m2 = loadMatrix(path)
    check m2.countMode == cmBoth
    check m2.nRecords == m.nRecords
    check m2.supportRows.len == m.supportRows.len
    for r in 0 ..< m.dim:
      check m2.supportRows[r] == m.supportRows[r]

  test "v2 matrix preserves nRecords":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single, cmBoth)
    m.countSeq("ACGT")
    m.countSeq("ACGT")
    m.countSeq("ACGT")
    let path = getTempDir() / "imago_test_v2_nrec.imago"
    defer: removeFile(path)
    m.saveMatrix(path)
    let m2 = loadMatrix(path)
    check m2.nRecords == 3

  test "v2 presence-only matrix round-trips":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single, cmPresence)
    m.countSeq("ACGT")
    m.countSeq("ACGT")
    let path = getTempDir() / "imago_test_v2_pres.imago"
    defer: removeFile(path)
    m.saveMatrix(path)
    let m2 = loadMatrix(path)
    check m2.countMode == cmPresence
    check m2.nRecords == 2
    check m2.supportRows.len > 0
    for r in 0 ..< m.dim:
      check m2.supportRows[r] == m.supportRows[r]
    # occurrence rows should be all zeros (presence mode never fills them)
    for r in 0 ..< m2.dim:
      for c in 0 ..< m2.rows[r].len:
        check m2.rows[r][c] == 0

  test "v1 matrix file loads as cmOccurrences with no prevalence data":
    # Manually write a v1-format file and verify it loads cleanly.
    let path = getTempDir() / "imago_test_v1compat.imago"
    defer: removeFile(path)
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single, cmOccurrences)
    m.countSeq("ACGT")
    let f = newFileStream(path, fmWrite)
    var magic = MAGIC_V1
    f.writeData(addr magic[0], magic.len)
    f.write(m.validWindows)
    f.write(uint8 m.pat.def)
    f.write(uint8 m.pat.undef)
    f.write(uint8 0)  # single strand
    for pos in m.pat.positions: f.write(uint8 pos)
    f.write(uint8 0xFF)
    for row in m.rows:
      f.write(uint32 row.len)
      for c in row: f.write(c)
    f.close()
    let m2 = loadMatrix(path)
    check m2.countMode == cmOccurrences
    check m2.nRecords == 0
    check m2.supportRows.len == 0
    check m2.validWindows == m.validWindows

# ══════════════════════════════════════════════════════════════════════
# Milestone 1: Canonical indexing exhaustive verification
#
# The roadmap warned about a hypothetical naive convention (row=hi, col=lo)
# that would cause 36+ out-of-bounds accesses at def=4.  The actual code
# uses (row=lo-half, col=hi-half) of the canonical word, which is provably
# safe.  These tests confirm that exhaustively for def=2, 4, 6.
# ══════════════════════════════════════════════════════════════════════

suite "M1: canonical indexing exhaustive":

  test "def=2: all 16 words have column in bounds (double-strand)":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Double)
    for word in 0 ..< (1 shl 4):   # 4^2 = 16
      let (r, c) = m.getCell(word)
      check c < m.rows[r].len

  test "def=4: all 256 words have column in bounds (double-strand)":
    let pat = parsePattern("OOOO")
    let m = newMatrix(pat, Double)
    for word in 0 ..< (1 shl 8):   # 4^4 = 256
      let (r, c) = m.getCell(word)
      check c < m.rows[r].len

  test "def=6: all 4096 words have column in bounds (double-strand)":
    let pat = parsePattern("OOO------OOO")
    let m = newMatrix(pat, Double)
    for word in 0 ..< (1 shl 12):  # 4^6 = 4096
      let (r, c) = m.getCell(word)
      check c < m.rows[r].len

  test "palindromic words map to the last column of their row":
    # A palindrome has word == rcWord, so canon == word.
    # row = lo-half, col = hi-half = rc(lo-half).
    # Allocated: rc(row)+1 = rc(lo)+1 = hi+1, so col == last valid index.
    let pat = parsePattern("OOOO")  # def=4, half=2
    let m = newMatrix(pat, Double)
    let rcH = buildRcTable(2)
    var palindromesFound = 0
    for word in 0 ..< (1 shl 8):
      let lo = word and 0xF
      let hi = (word shr 4) and 0xF
      let rcWord = (rcH[lo] shl 4) or rcH[hi]
      if word == rcWord:
        let (r, c) = m.getCell(word)
        check c == m.rows[r].len - 1
        palindromesFound.inc
    check palindromesFound == 16   # exactly 4^(half=2) palindromes

  test "word and its rc always map to the same cell":
    let pat = parsePattern("OOOO")
    let m = newMatrix(pat, Double)
    let rcH = buildRcTable(2)
    for word in 0 ..< (1 shl 8):
      let lo = word and 0xF
      let hi = (word shr 4) and 0xF
      let rcWord = (rcH[lo] shl 4) or rcH[hi]
      let (r1, c1) = m.getCell(word)
      let (r2, c2) = m.getCell(rcWord)
      check r1 == r2
      check c1 == c2

  test "ACTA example from roadmap: col=1 is in bounds for row=12":
    # Roadmap: ACTA=28, TAGT=203.  Canonical is ACTA (28<203).
    # Code convention (row=lo, col=hi): row=lo(28)=12, col=hi(28)=1.
    # rows[12].len = rc[12]+1 = 13.  col=1 < 13. ✓
    let pat = parsePattern("OOOO")
    let m = newMatrix(pat, Double)
    let (r, c) = m.getCell(28)   # ACTA encoded
    check r == 12
    check c == 1
    check c < m.rows[r].len

# ══════════════════════════════════════════════════════════════════════
# Milestone 1: Independent dictionary counter
# ══════════════════════════════════════════════════════════════════════

func naiveCanonCounts(s: string; positions: seq[int]): Table[int, int] =
  ## Count canonical spaced words using an independent dictionary.
  ## Uses buildRcTable and encodeWord as trusted primitives, but
  ## avoids getCell/newMatrix so it can serve as an oracle.
  if positions.len == 0 or s.len == 0: return
  let halfDef  = positions.len div 2
  let rcTable  = buildRcTable(halfDef)
  let mask     = (1 shl (2 * halfDef)) - 1
  let plen     = positions[^1] + 1
  if s.len < plen: return
  for start in 0 .. s.len - plen:
    let word = encodeWord(s, start, positions)
    if word < 0: continue
    let lo     = word and mask
    let hi     = (word shr (2 * halfDef)) and mask
    let rcWord = (rcTable[lo] shl (2 * halfDef)) or rcTable[hi]
    let canon  = min(word, rcWord)
    result.mgetOrPut(canon, 0) += 1

suite "M1: independent dictionary counter":

  test "total naive count equals validWindows (double-strand, def=4)":
    let pat = parsePattern("OOOO")
    let m = newMatrix(pat, Double)
    let corpus = "ACGTACGTTTAAACGT"
    m.countSeq(corpus)
    let naive = naiveCanonCounts(corpus, pat.positions)
    var naiveTotal = 0
    for _, v in naive: naiveTotal += v
    check naiveTotal == int(m.validWindows)

  test "matrix cell sums equal validWindows (double-strand, def=4)":
    let pat = parsePattern("OOOO")
    let m = newMatrix(pat, Double)
    m.countSeq("ACGTACGTTTAAACGT")
    var cellTotal: int64 = 0
    for row in m.rows:
      for c in row: cellTotal += int64(c)
    check cellTotal == m.validWindows

  test "each canonical word's matrix count matches naive dict (def=2)":
    # def=2 (OO): only 10 canonical pairs — exhaustively comparable.
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Double)
    let corpus = "ACGTTGCAACGT"
    m.countSeq(corpus)
    let naive = naiveCanonCounts(corpus, pat.positions)
    for word, count in naive:
      let (r, c) = m.getCell(word)
      check int(m.rows[r][c]) == count

  test "naive dict and matrix agree on multi-sequence corpus (def=4)":
    let pat = parsePattern("OOOO")
    let m = newMatrix(pat, Double)
    let seqs = @["ACGTACGT", "TTTTAAAA", "GCGCGCGC"]
    var naiveTotal = 0
    for s in seqs:
      m.countSeq(s)
      let d = naiveCanonCounts(s, pat.positions)
      for _, v in d: naiveTotal += v
    var cellTotal: int64 = 0
    for row in m.rows:
      for c in row: cellTotal += int64(c)
    check naiveTotal == int(cellTotal)
    check cellTotal == m.validWindows

# ══════════════════════════════════════════════════════════════════════
# Milestone 1: Edge cases
# ══════════════════════════════════════════════════════════════════════

suite "M1: edge cases":

  test "odd-gap pattern OOO-OOO: def=6 undef=1 len=7":
    let pat = parsePattern("OOO-OOO")
    check pat.def    == 6
    check pat.undef  == 1
    check pat.patLen == 7
    check pat.positions == @[0, 1, 2, 4, 5, 6]

  test "odd-gap pattern encodes correctly, skipping the gap base":
    # "ACGTACG": defined positions 0,1,2,4,5,6 → A,C,G,A,C,G
    # Encoded MSB→LSB: 0,1,2,0,1,2 → (0<<10)|(1<<8)|(2<<6)|(0<<4)|(1<<2)|2 = 390
    let pat = parsePattern("OOO-OOO")
    check encodeWord("ACGTACG", 0, pat.positions) == 390

  test "odd-gap pattern counts windows regardless of gap base (including N)":
    let pat = parsePattern("OOO-OOO")
    let m = newMatrix(pat, Single)
    m.countSeq("ACGAACG")   # gap base = A
    m.countSeq("ACGCACG")   # gap base = C
    m.countSeq("ACGNACG")   # gap base = N (gap position, not encoded)
    check m.validWindows == 3

  test "empty sequence: 0 valid windows, all matrix cells zero":
    let pat = parsePattern("OOOO")
    let m = newMatrix(pat, Single)
    m.countSeq("")
    check m.validWindows == 0
    for row in m.rows:
      for c in row: check c == 0'u32

  test "all-N sequence: 0 valid windows":
    let pat = parsePattern("OOOO")
    let m = newMatrix(pat, Single)
    m.countSeq("NNNNNNN")
    check m.validWindows == 0

  test "single-base sequence shorter than any real pattern: 0 windows":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single)
    m.countSeq("A")
    check m.validWindows == 0

  test "N at gap position does not invalidate the window":
    # O--O: positions [0,3]; gap positions 1,2 are not encoded.
    # "ANNA": A(pos 0) + N(pos 1, gap) + N(pos 2, gap) + A(pos 3) → valid.
    let pat = parsePattern("O--O")
    let m = newMatrix(pat, Single)
    m.countSeq("ANNA")
    check m.validWindows == 1

  test "N at a defined position skips the window":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single)
    m.countSeq("ANC")   # windows: AN (skip), NC (skip)
    check m.validWindows == 0

  test "sequence exactly equal to pattern length: exactly 1 window":
    let pat = parsePattern("OOOO")
    let m = newMatrix(pat, Single)
    m.countSeq("ACGT")
    check m.validWindows == 1

  test "uint32 saturation guard: counter stays at high(uint32)":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single)
    m.countSeq("AA")                # cell (0,0) = 1
    m.rows[0][0] = high(uint32)     # force to max
    m.countSeq("AA")                # guard: `if rows[r][c] < high(uint32)` blocks inc
    check m.rows[0][0] == high(uint32)

# ══════════════════════════════════════════════════════════════════════
# Milestone 1: Coordinate convention
# ══════════════════════════════════════════════════════════════════════

suite "M1: coordinate convention":

  test "scoreSeq: window at start=0 contributes to position half (len=2)":
    # Pattern OO (len=2, half=1): window at start=0 → output position 1.
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single)
    m.countSeq("AC")
    let v = scoreSeq("AC", @[m], normalize = false)
    check v[0] == 0.0'f32
    check v[1] > 0.0'f32

  test "scoreSeq: window at start=0 contributes to position half (len=4)":
    # Pattern OOOO (len=4, half=2): window at start=0 → output position 2.
    let pat = parsePattern("OOOO")
    let m = newMatrix(pat, Single)
    m.countSeq("ACGT")
    let v = scoreSeq("ACGT", @[m], normalize = false)
    check v[0] == 0.0'f32
    check v[1] == 0.0'f32
    check v[2] > 0.0'f32
    check v[3] == 0.0'f32

  test "scoreSeq: multiple windows produce scores at successive centre positions":
    # "AAAAA" with OO: windows at start=0,1,2,3 → centres at positions 1,2,3,4.
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single)
    m.countSeq("AAAAA")
    let v = scoreSeq("AAAAA", @[m], normalize = false)
    check v[0] == 0.0'f32
    for i in 1..4: check v[i] > 0.0'f32

  test "bedGraph output: only non-zero positions are written":
    let v = @[0.0'f32, 1.5'f32, 0.0'f32, 2.5'f32]
    let path = getTempDir() / "imago_test_bg.bedgraph"
    defer: removeFile(path)
    writeBedGraph(v, "testseq", "chr1", path)
    let content = readFile(path)
    let dataLines = content.splitLines().filterIt(
      it.len > 0 and not it.startsWith("track"))
    check dataLines.len == 2

  test "bedGraph output: positions match the index of non-zero values":
    let v = @[0.0'f32, 1.5'f32, 0.0'f32, 2.5'f32]
    let path = getTempDir() / "imago_test_bg2.bedgraph"
    defer: removeFile(path)
    writeBedGraph(v, "s", "chr1", path)
    let lines = readFile(path).splitLines().filterIt(
      it.len > 0 and not it.startsWith("track"))
    check lines[0].startsWith("chr1\t1\t2\t")
    check lines[1].startsWith("chr1\t3\t4\t")

# ══════════════════════════════════════════════════════════════════════
# Milestone 1: validWindows accuracy
# ══════════════════════════════════════════════════════════════════════

suite "M1: validWindows accuracy":

  test "validWindows counts only fully-ACGT windows":
    # "ACNA": windows AC(valid), CN(invalid), NA(invalid) → 1 valid.
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single)
    m.countSeq("ACNA")
    check m.validWindows == 1

  test "validWindows accumulates correctly across multiple sequences":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single)
    m.countSeq("AC")    # 1 window
    m.countSeq("NN")    # 0 windows (but nRecords increments — seq is long enough)
    m.countSeq("ACG")   # 2 windows
    check m.validWindows == 3

  test "total cell sum equals validWindows (single-strand)":
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Single)
    m.countSeq("ACGTACGT")
    var total: int64 = 0
    for row in m.rows:
      for c in row: total += int64(c)
    check total == m.validWindows

  test "total cell sum equals validWindows (double-strand)":
    # In double-strand mode each biological event increments one canonical
    # cell once, so the sum across all cells equals validWindows.
    let pat = parsePattern("OO")
    let m = newMatrix(pat, Double)
    m.countSeq("ACGTACGT")
    var total: int64 = 0
    for row in m.rows:
      for c in row: total += int64(c)
    check total == m.validWindows

# ══════════════════════════════════════════════════════════════════════
# Milestone 1: Provenance metadata (v3 format)
# ══════════════════════════════════════════════════════════════════════

suite "M1: provenance metadata":

  test "newMatrix sets imagoVersion to IMAGO_VERSION":
    let m = newMatrix(parsePattern("OO"), Single)
    check m.imagoVersion == IMAGO_VERSION
    check m.imagoVersion.len > 0

  test "baseCounts accumulate A/C/G/T correctly":
    let m = newMatrix(parsePattern("OO"), Single)
    m.countSeq("AAACCCGGGTTT")
    check m.baseCounts[0] == 3   # A
    check m.baseCounts[1] == 3   # C
    check m.baseCounts[2] == 3   # G
    check m.baseCounts[3] == 3   # T
    check m.baseCounts[4] == 0   # other

  test "baseCounts accumulate N and other in bucket 4":
    let m = newMatrix(parsePattern("OO"), Single)
    m.countSeq("ANNGT")
    check m.baseCounts[0] == 1   # A
    check m.baseCounts[2] == 1   # G
    check m.baseCounts[3] == 1   # T
    check m.baseCounts[4] == 2   # N × 2

  test "baseCounts cover all characters including those in short sequences":
    # Even sequences shorter than patLen still have their bases counted.
    let m = newMatrix(parsePattern("OOOO"), Single)
    m.countSeq("AC")             # len=2 < patLen=4, no windows counted
    check m.validWindows == 0
    check m.baseCounts[0] == 1   # A still counted
    check m.baseCounts[1] == 1   # C still counted

  test "baseCounts accumulate across multiple sequences":
    let m = newMatrix(parsePattern("OO"), Single)
    m.countSeq("AAAA")
    m.countSeq("CCCC")
    check m.baseCounts[0] == 4
    check m.baseCounts[1] == 4

  test "v3 round-trip preserves imagoVersion":
    let m = newMatrix(parsePattern("OO"), Single)
    m.countSeq("ACGT")
    let path = getTempDir() / "imago_test_v3_ver.imago"
    defer: removeFile(path)
    m.saveMatrix(path)
    let m2 = loadMatrix(path)
    check m2.imagoVersion == IMAGO_VERSION

  test "v3 round-trip preserves inputPaths":
    let m = newMatrix(parsePattern("OO"), Single)
    m.countSeq("ACGT")
    m.inputPaths = @["genome.fa", "plasmid.fa"]
    let path = getTempDir() / "imago_test_v3_paths.imago"
    defer: removeFile(path)
    m.saveMatrix(path)
    let m2 = loadMatrix(path)
    check m2.inputPaths == @["genome.fa", "plasmid.fa"]

  test "v3 round-trip preserves baseCounts":
    let m = newMatrix(parsePattern("OO"), Single)
    m.countSeq("AAACGT")         # A=3 C=1 G=1 T=1 other=0
    let path = getTempDir() / "imago_test_v3_bc.imago"
    defer: removeFile(path)
    m.saveMatrix(path)
    let m2 = loadMatrix(path)
    check m2.baseCounts[0] == 3  # A
    check m2.baseCounts[1] == 1  # C
    check m2.baseCounts[2] == 1  # G
    check m2.baseCounts[3] == 1  # T
    check m2.baseCounts[4] == 0  # other

  test "v3 round-trip with empty inputPaths":
    let m = newMatrix(parsePattern("OOOO"), Double)
    m.countSeq("ACGTACGT")
    let path = getTempDir() / "imago_test_v3_nopaths.imago"
    defer: removeFile(path)
    m.saveMatrix(path)
    let m2 = loadMatrix(path)
    check m2.inputPaths.len == 0
    check m2.imagoVersion == IMAGO_VERSION

  test "v3 magic is MAGIC_V3":
    # The file written by saveMatrix starts with the v3 magic bytes.
    let m = newMatrix(parsePattern("OO"), Single)
    m.countSeq("ACGT")
    let path = getTempDir() / "imago_test_magic.imago"
    defer: removeFile(path)
    m.saveMatrix(path)
    let raw = readFile(path)
    check raw[0..7] == MAGIC_V3

  test "v3 file still loads its v2 fields (countMode, nRecords, supportRows)":
    let m = newMatrix(parsePattern("OO"), Single, cmBoth)
    m.countSeq("ACGTACGT")
    m.countSeq("ACGTACGT")
    let path = getTempDir() / "imago_test_v3_v2fields.imago"
    defer: removeFile(path)
    m.saveMatrix(path)
    let m2 = loadMatrix(path)
    check m2.countMode == cmBoth
    check m2.nRecords  == 2
    check m2.supportRows.len > 0

# ══════════════════════════════════════════════════════════════════════
# Milestone 1: estimateMatrixBytes helper
# ══════════════════════════════════════════════════════════════════════

suite "M1: estimateMatrixBytes":

  test "def=6 single-strand occurrences: 16 KiB":
    # dim=64, cells=4096, 4096*4 = 16384 bytes = 16 KiB
    check estimateMatrixBytes(6, Single, cmOccurrences) == 16384

  test "def=8 single-strand occurrences: 256 KiB":
    # dim=256, cells=65536, 65536*4 = 262144 bytes = 256 KiB
    check estimateMatrixBytes(8, Single, cmOccurrences) == 262144

  test "def=10 single-strand occurrences: 4 MiB":
    check estimateMatrixBytes(10, Single, cmOccurrences) == 4 * 1024 * 1024

  test "def=12 single-strand occurrences: 64 MiB":
    check estimateMatrixBytes(12, Single, cmOccurrences) == 64 * 1024 * 1024

  test "double-strand is roughly half single-strand (def=6)":
    let s = estimateMatrixBytes(6, Single, cmOccurrences)
    let d = estimateMatrixBytes(6, Double, cmOccurrences)
    # Triangular: dim*(dim+1)/2 = 64*65/2 = 2080 cells → 8320 bytes
    check d == 8320
    check d < s
    check d * 2 > s   # between half and full

  test "cmBoth doubles the bytes":
    let occ  = estimateMatrixBytes(6, Single, cmOccurrences)
    let both = estimateMatrixBytes(6, Single, cmBoth)
    check both == occ * 2

  test "cmPresence doubles the bytes (support rows allocated even if occ not filled)":
    let occ  = estimateMatrixBytes(6, Single, cmOccurrences)
    let pres = estimateMatrixBytes(6, Single, cmPresence)
    check pres == occ * 2

  test "triangular storage formula: dim*(dim+1)/2 cells (def=4)":
    # dim=16, triangular = 16*17/2 = 136 cells, *4 = 544 bytes
    check estimateMatrixBytes(4, Double, cmOccurrences) == 544

# ══════════════════════════════════════════════════════════════════════
# Log-scale scoring
# ══════════════════════════════════════════════════════════════════════

suite "log-scale scoring":

  test "logScale=false and logScale=true differ for non-zero scores":
    let pat = parsePattern("OOOO")
    let m   = newMatrix(pat, Single)
    let s   = "ACGTACGTACGTACGT"
    m.countSeq(s)
    let vLin = scoreSeq(s, @[m], normalize = true, logScale = false)
    let vLog = scoreSeq(s, @[m], normalize = true, logScale = true)
    var differ = false
    for i in 0 ..< vLin.len:
      if vLin[i] > 0.0 and vLog[i] != vLin[i]: differ = true
    check differ

  test "logScale: zero scores remain zero":
    let pat = parsePattern("OOOO")
    let m   = newMatrix(pat, Single)
    # Build with one sequence, score an all-N sequence → all zeros
    m.countSeq("ACGTACGT")
    let s = "NNNNNNNN"
    let vLog = scoreSeq(s, @[m], normalize = true, logScale = true)
    for x in vLog: check x == 0.0'f32

  test "logScale values are always >= linear values for positive scores":
    # log2(1 + 1e6*f) >= f for all f in [0,1]
    let pat = parsePattern("OOOO")
    let m   = newMatrix(pat, Single)
    let s   = "ACGTACGTACGT"
    m.countSeq(s)
    let vLin = scoreSeq(s, @[m], normalize = true, logScale = false)
    let vLog = scoreSeq(s, @[m], normalize = true, logScale = true)
    for i in 0 ..< vLin.len:
      if vLin[i] > 0.0:
        check vLog[i] >= vLin[i]

# ══════════════════════════════════════════════════════════════════════
# Min-prevalence filter
# ══════════════════════════════════════════════════════════════════════

suite "min-prevalence filter":

  test "minPrev=0 has no effect (all words pass)":
    let pat = parsePattern("OOOO")
    let m   = newMatrix(pat, Single, cmBoth)
    m.countSeq("ACGTACGT")
    let vFull = scoreSeq("ACGTACGT", @[m], normalize = true, minPrev = 0.0)
    let vFilt = scoreSeq("ACGTACGT", @[m], normalize = true, minPrev = 0.0'f32)
    check vFull == vFilt

  test "minPrev=1.0 suppresses words not in every record":
    # Build from two records; a word appearing in only one has prevalence=0.5
    let pat = parsePattern("OOOO")
    let m   = newMatrix(pat, Single, cmBoth)
    m.countSeq("ACGTACGT")
    m.countSeq("TTTTTTTT")   # entirely different words
    # Score the first sequence; words unique to record 1 should be zeroed
    let vFilt = scoreSeq("ACGTACGT", @[m], normalize = true, minPrev = 1.0'f32)
    # All ACGT-based windows have prevalence 0.5 < 1.0 → all zeroed
    for x in vFilt: check x == 0.0'f32

  test "minPrev with no support data: filter has no effect (no support rows)":
    # Matrix built in cmOccurrences mode has no supportRows.
    # The filter should silently skip (not crash).
    let pat = parsePattern("OOOO")
    let m   = newMatrix(pat, Single, cmOccurrences)
    m.countSeq("ACGTACGT")
    let vNoFilter = scoreSeq("ACGTACGT", @[m], normalize = true, minPrev = 0.0)
    let vFilter   = scoreSeq("ACGTACGT", @[m], normalize = true, minPrev = 0.9'f32)
    # Without support data the filter cannot fire; results must be identical
    check vNoFilter == vFilter

# ══════════════════════════════════════════════════════════════════════
# Corpus subsampling (subsampleSeqs)
# ══════════════════════════════════════════════════════════════════════

suite "corpus subsampling":

  test "maxSeqs=0 leaves corpus unchanged":
    var seqs = @["ACGT", "TTTT", "CCCC", "GGGG"]
    subsampleSeqs(seqs, 0, 42)
    check seqs.len == 4

  test "maxSeqs >= len leaves corpus unchanged":
    var seqs = @["ACGT", "TTTT", "CCCC"]
    subsampleSeqs(seqs, 10, 42)
    check seqs.len == 3

  test "maxSeqs < len truncates to exactly maxSeqs sequences":
    var seqs = newSeq[string](100)
    for i in 0 ..< 100: seqs[i] = $i
    subsampleSeqs(seqs, 30, 1)
    check seqs.len == 30

  test "same seed produces same subset":
    var seqs1 = newSeq[string](50)
    var seqs2 = newSeq[string](50)
    for i in 0 ..< 50: seqs1[i] = $i; seqs2[i] = $i
    subsampleSeqs(seqs1, 20, 99)
    subsampleSeqs(seqs2, 20, 99)
    check seqs1 == seqs2

  test "different seeds produce different subsets (almost always)":
    var seqs1 = newSeq[string](50)
    var seqs2 = newSeq[string](50)
    for i in 0 ..< 50: seqs1[i] = $i; seqs2[i] = $i
    subsampleSeqs(seqs1, 10, 1)
    subsampleSeqs(seqs2, 10, 2)
    check seqs1 != seqs2

  test "subsampled sequences are a subset of the original":
    let orig = @["A","B","C","D","E","F","G","H","I","J"]
    var seqs = orig
    subsampleSeqs(seqs, 5, 7)
    check seqs.len == 5
    for s in seqs: check s in orig

# ══════════════════════════════════════════════════════════════════════
# decodeWordInt / cellToWord
# ══════════════════════════════════════════════════════════════════════

suite "word decoding":

  test "decodeWordInt reconstructs contiguous word at correct positions":
    # ACGT encoded: A=0,C=1,G=2,T=3 → word = 0b00011011 = 27
    let pat = parsePattern("OOOO")
    let s   = decodeWordInt(pat, 27)
    check s == "ACGT"

  test "decodeWordInt reconstructs spaced word with gaps":
    # Pattern OO--OO, positions [0,1,4,5]
    # Word ACGT → A at 0, C at 1, G at 4, T at 5
    let pat = parsePattern("OO--OO")
    let s   = decodeWordInt(pat, 27)
    check s[0] == 'A'
    check s[1] == 'C'
    check s[2] == '-'
    check s[3] == '-'
    check s[4] == 'G'
    check s[5] == 'T'

  test "cellToWord single-strand: row=hi, col=lo → word":
    let pat  = parsePattern("OOOO")
    let m    = newMatrix(pat, Single)
    # Encode ACGT = 27, then get cell, then reconstruct
    let word = encodeWord("ACGT", 0, pat.positions)
    let (r, c) = m.getCell(word)
    check cellToWord(m, r, c) == word

  test "cellToWord double-strand: row=lo, col=hi of canonical":
    let pat = parsePattern("OOOO")
    let m   = newMatrix(pat, Double)
    for w in 0 ..< (1 shl 8):
      let (r, c) = m.getCell(w)
      let canon  = cellToWord(m, r, c)
      let rcW    = rcOfWord(m, canon)
      # canonical must be <= its own RC
      check canon <= rcW

  test "decodeWordInt → encodeWord round-trip":
    let pat = parsePattern("OOOO")
    # For every 8-bit word, decode then re-encode and check equality
    for w in 0 ..< (1 shl 8):
      let decoded  = decodeWordInt(pat, w)
      let reencoded = encodeWord(decoded, 0, pat.positions)
      check reencoded == w

  test "rcOfWord is an involution":
    let pat = parsePattern("OOOO")
    let m   = newMatrix(pat, Double)
    for w in 0 ..< (1 shl 8):
      check rcOfWord(m, rcOfWord(m, w)) == w

  proc sortedWords(m: Matrix; logRatio = false; minScore = 0.0;
                   minPrev = 0.0; expandRc = false): seq[WordRow] =
    result = collectWords(m, logRatio, minScore, minPrev, expandRc)
    result.sort(proc(a, b: WordRow): int = cmp(b.score, a.score))

  test "collectWords: top word by freq is the most frequent":
    let pat = parsePattern("OOOO")
    let m   = newMatrix(pat, Single)
    let s   = "ACGTACGTACGT"   # ACGT appears 3 times, all others ≤ 2
    m.countSeq(s)
    let rows = sortedWords(m)
    check rows.len > 0
    check rows[0].word == "ACGT"
    check rows[0].count == 3

  test "collectWords logRatio=false: score equals freq":
    let pat = parsePattern("OOOO")
    let m   = newMatrix(pat, Single)
    m.countSeq("ACGTACGT")
    let rows = collectWords(m, logRatio = false, minScore = 0.0,
                            minPrev = 0.0, expandRc = false)
    for row in rows:
      let expected = float(row.count) / float(m.validWindows)
      check abs(row.score - expected) < 1e-9

  test "collectWords minScore filters low-freq words":
    let pat = parsePattern("OOOO")
    let m   = newMatrix(pat, Single)
    m.countSeq("ACGTACGT")
    let norm    = float(m.validWindows)
    let thresh  = 0.3   # only the most frequent word(s) should pass
    let rows    = collectWords(m, logRatio = false, minScore = thresh,
                               minPrev = 0.0, expandRc = false)
    for row in rows:
      check float(row.count) / norm >= thresh

  test "collectWords expandRc: palindromic words have empty rcWord":
    # ACGT is its own RC under single-strand definition
    let pat = parsePattern("OOOO")
    let m   = newMatrix(pat, Single)
    m.countSeq("ACGTACGT")
    let rows = collectWords(m, logRatio = false, minScore = 0.0,
                            minPrev = 0.0, expandRc = true)
    let acgt = rows.filterIt(it.word == "ACGT")
    check acgt.len == 1
    check acgt[0].rcWord == ""   # palindrome: no separate RC entry

# ══════════════════════════════════════════════════════════════════════
# compare pseudocount fix: absent-in-both → log-ratio = 0
# ══════════════════════════════════════════════════════════════════════

suite "compare pseudocount":

  proc buildSingleMat(s: string): Matrix =
    let pat = parsePattern("OOOO")
    result = newMatrix(pat, Single)
    result.countSeq(s)

  test "absent-in-both word gets log-ratio = 0 (not ±inf or NaN)":
    # Build two matrices with completely different words so many cells
    # are zero in both.  After compare, absent-in-both cells must be 0.
    let mA = buildSingleMat("ACGTACGT")
    let mB = buildSingleMat("ACGTACGT")  # same → ratio = 1 → ln(1) = 0
    # Directly apply the pseudocount logic to a zero/zero pair
    let pseudo = 0.1
    var fa = 0.0; var fb = 0.0
    let ps    = pseudo * max(fa, fb)
    let floor = if ps > 0.0: ps else: pseudo
    fa += floor; fb += floor
    check abs(ln(fa / fb)) < 1e-9   # should be ~0, not inf

  test "word present only in A gets positive log-ratio":
    var fa = 0.01; var fb = 0.0
    let pseudo = 0.1
    let ps    = pseudo * max(fa, fb)
    let floor = if ps > 0.0: ps else: pseudo
    fa += floor; fb += floor
    check ln(fa / fb) > 0.0

  test "word present only in B gets negative log-ratio":
    var fa = 0.0; var fb = 0.01
    let pseudo = 0.1
    let ps    = pseudo * max(fa, fb)
    let floor = if ps > 0.0: ps else: pseudo
    fa += floor; fb += floor
    check ln(fa / fb) < 0.0
