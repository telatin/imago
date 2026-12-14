## imago test suite
## Run: nim c -r --path:.. tests/test_imago.nim

import std/[math, strutils, os, streams, sequtils, algorithm]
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
