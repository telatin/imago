## imago — spaced-word image vectors for DNA sequences
## v0.2.0
##
## A modern reimplementation of DNAC (Campagna, 2007).
## Spaced-word (gapped pattern) frequency matrices → per-sequence
## image vectors, with bedGraph/TSV output and subcommand CLI.
##
## Dependencies (nimble install cligen readfx):
##   cligen  >= 1.6
##   readfx  >= 0.0.4   (Andrea Telatin's nim-readfx)
##
## Build:   nim c -d:release -o:imago imago.nim
## Install: nimble install cligen readfx

import std/[strutils, strformat, math, streams, sequtils, sets, os, terminal, times, random, algorithm]
import readfx
import cligen
import malebolgia

# ══════════════════════════════════════════════════════════════════════
# Base encoding
# ══════════════════════════════════════════════════════════════════════

func makeEncTable(): array[256, int8] =
  for i in 0 ..< 256: result[i] = -1
  result[int 'A'] = 0; result[int 'a'] = 0
  result[int 'C'] = 1; result[int 'c'] = 1
  result[int 'G'] = 2; result[int 'g'] = 2
  result[int 'T'] = 3; result[int 't'] = 3

const BASE_ENC = makeEncTable()

const IMAGO_VERSION = "0.2.0"

# ══════════════════════════════════════════════════════════════════════
# Pattern
# ══════════════════════════════════════════════════════════════════════

type
  StrandMode = enum Single = "single", Double = "double"
  CountMode  = enum cmOccurrences = "occurrences", cmPresence = "presence", cmBoth = "both"
  Metric     = enum mAbundance = "abundance", mPrevalence = "prevalence", mMultiplicity = "multiplicity"

  Pattern = object
    positions: seq[int]  ## defined-position offsets; len = def
    def:  int            ## number of defined positions (even)
    undef: int           ## number of gap positions (even)

func patLen(p: Pattern): int =
  if p.positions.len == 0: 0 else: p.positions[^1] + 1

func patString(p: Pattern): string =
  result = newString(p.patLen)
  for i in result.mitems: i = '-'
  for pos in p.positions: result[pos] = 'O'

func parsePattern(s: string): Pattern =
  for i, c in s:
    if c == 'O': result.positions.add(i)
  result.def   = result.positions.len
  result.undef = s.len - result.def

# ── generation ──────────────────────────────────────────────────────

proc buildPat(def, undef, choose, total, half: int; combo: seq[int]): Pattern =
  result.def = def; result.undef = undef
  result.positions = newSeq[int](def)
  result.positions[0] = 0
  for i in 0 ..< choose: result.positions[i + 1] = combo[i]
  for i in 0 ..< half:
    result.positions[def - 1 - i] = total - 1 - result.positions[i]

iterator genPatterns(def, undef: int; locked: bool; maxPat: int): Pattern =
  ## Enumerate reverse-symmetric spaced-word patterns.
  ## def must be a positive even integer ≥ 2.
  ## undef may be any non-negative integer (odd gaps produce odd-length patterns
  ## whose center base is always a gap, e.g. def=6 undef=1 → OOO-OOO).
  if def < 2 or def mod 2 != 0:
    raise newException(ValueError, "--def must be a positive even integer ≥ 2")
  if undef < 0:
    raise newException(ValueError, "--undef must be a non-negative integer")

  let half   = def div 2
  let total  = def + undef
  let span   = total div 2   # half-pattern span
  let choose = half - 1      # interior half-positions to choose
  let slots  = span - 1      # from {1 .. span-1}

  var count = 0
  var done  = false

  if choose <= 0:
    let p = buildPat(def, undef, choose, total, half, @[])
    if not locked or p.patLen == total: yield p
  else:
    var combo = newSeq[int](choose)
    for i in 0 ..< choose: combo[i] = i + 1

    while not done:
      let p = buildPat(def, undef, choose, total, half, combo)
      if not locked or p.patLen == total:
        yield p
        count.inc
        if maxPat > 0 and count >= maxPat: done = true

      if not done:
        var i = choose - 1
        while i >= 0 and combo[i] >= slots - choose + i + 1: i.dec
        if i < 0: done = true
        else:
          combo[i].inc
          for j in i + 1 ..< choose: combo[j] = combo[i] + (j - i)

iterator genPatternsSweep(def, maxUndef: int; locked: bool; maxPat: int): Pattern =
  ## Yield all reverse-symmetric patterns for a fixed def across
  ## every gap size from undef=0 up to undef=maxUndef.
  ## Equivalent to running genPatterns for each undef in that range.
  var total = 0
  var done  = false
  for u in 0 .. maxUndef:
    if done: break
    for p in genPatterns(def, u, locked, 0):
      yield p
      total.inc
      if maxPat > 0 and total >= maxPat:
        done = true
        break

proc loadPatternFile(filename: string): seq[Pattern] =
  for line in lines(filename):
    let s = line.strip()
    if s.len == 0 or s.startsWith('#'): continue
    let raw = if '\t' in s: s.rsplit('\t', 1)[^1].strip() else: s
    result.add(parsePattern(raw))

# ══════════════════════════════════════════════════════════════════════
# Matrix
# ══════════════════════════════════════════════════════════════════════

type
  Matrix = ref object
    dim:          int
    rows:         seq[seq[uint32]]
    supportRows:  seq[seq[uint32]]  ## per-word record count (presence/both mode)
    revcomp:      seq[int]          ## rc lookup for half-words (len = dim)
    validWindows: int64
    nRecords:     int64             ## eligible records (len >= patLen)
    pat:          Pattern
    strand:       StrandMode
    countMode:    CountMode
    ## provenance (v3)
    imagoVersion: string            ## software version that built this matrix
    inputPaths:   seq[string]       ## corpus file paths
    baseCounts:   array[5, int64]   ## A(0) C(1) G(2) T(3) other(4) from corpus

func buildRcTable(halfDef: int): seq[int] =
  ## Reverse-complement index for half-words of halfDef bases.
  let size = 1 shl (2 * halfDef)
  result = newSeq[int](size)
  for w in 0 ..< size:
    var rc = 0; var tmp = w
    for _ in 0 ..< halfDef:
      rc = (rc shl 2) or (3 - (tmp and 3))
      tmp = tmp shr 2
    result[w] = rc

func newMatrix(pat: Pattern; strand: StrandMode; countMode = cmOccurrences): Matrix =
  new result
  result.pat          = pat
  result.strand       = strand
  result.countMode    = countMode
  result.imagoVersion = IMAGO_VERSION
  let half = pat.def div 2
  let dim  = 1 shl (2 * half)
  result.dim     = dim
  result.revcomp = buildRcTable(half)
  result.rows    = newSeq[seq[uint32]](dim)
  if strand == Single:
    for r in 0 ..< dim: result.rows[r] = newSeq[uint32](dim)
  else:
    for r in 0 ..< dim: result.rows[r] = newSeq[uint32](result.revcomp[r] + 1)
  if countMode != cmOccurrences:
    result.supportRows = newSeq[seq[uint32]](dim)
    for r in 0 ..< dim: result.supportRows[r] = newSeq[uint32](result.rows[r].len)

func encodeWord(s: string; start: int; positions: seq[int]): int =
  ## Encode a spaced word; returns -1 on any non-ACGT base.
  for pos in positions:
    let b = BASE_ENC[int s[start + pos]]
    if b < 0: return -1
    result = (result shl 2) or int(b)

func getCell(m: Matrix; word: int): (int, int) =
  ## Return (row, col) for word in m.
  ##
  ## Double-strand convention: row = lo-half, col = hi-half of the canonical
  ## word (canonical = min(word, rcWord) under integer ordering).
  ##
  ## Row r is allocated revcomp[r]+1 columns (triangular storage).
  ## Safety invariant — col ≤ revcomp[row] always holds:
  ##   • canon = word  (word ≤ rcWord): col = hi ≤ revcomp[lo] = revcomp[row]
  ##     because hi > revcomp[lo] would imply word > rcWord, contradiction.
  ##   • canon = rcWord (word > rcWord): col = revcomp[lo] ≤ hi = revcomp[row]
  ##     by the symmetric argument.
  ## Note: (row=lo, col=hi) is the OPPOSITE of what the early roadmap draft
  ## described; the roadmap convention (row=hi, col=lo) would produce
  ## out-of-bounds accesses and was a documentation error, not a code bug.
  let half = m.pat.def div 2
  let mask = (1 shl (2 * half)) - 1
  if m.strand == Single:
    result = ((word shr (2 * half)) and mask, word and mask)
  else:
    let lo = word and mask
    let hi = (word shr (2 * half)) and mask
    let rcWord = (m.revcomp[lo] shl (2 * half)) or m.revcomp[hi]
    let canon  = if word <= rcWord: word else: rcWord
    result = (canon and mask, (canon shr (2 * half)) and mask)

proc countSeq(m: Matrix; s: string) =
  let plen = m.pat.patLen
  # Accumulate nucleotide composition for the whole sequence (provenance).
  for ch in s:
    let b = BASE_ENC[int ch]
    if b >= 0: m.baseCounts[b].inc
    else:      m.baseCounts[4].inc
  if s.len < plen: return
  m.nRecords.inc
  let trackPresence = m.countMode != cmOccurrences
  var seen: HashSet[int]
  if trackPresence: seen = initHashSet[int]()
  for start in 0 .. s.len - plen:
    let word = encodeWord(s, start, m.pat.positions)
    if word < 0: continue
    m.validWindows.inc
    let (r, c) = m.getCell(word)
    if m.countMode != cmPresence:
      if m.rows[r][c] < high(uint32): m.rows[r][c].inc
    if trackPresence:
      let key = r * m.dim + c
      if key notin seen:
        seen.incl(key)
        if m.supportRows[r][c] < high(uint32): m.supportRows[r][c].inc

func queryWord(m: Matrix; s: string; start: int): float32 =
  let word = encodeWord(s, start, m.pat.positions)
  if word < 0: return 0.0
  let (r, c) = m.getCell(word)
  if c < m.rows[r].len: float32(m.rows[r][c]) else: 0.0

func queryMetric(m: Matrix; s: string; start: int; metric: Metric): float32 =
  ## Query a word score using the specified metric.
  ## For mAbundance: raw occurrence count (use scoreSeq with normalize for C/N).
  ## For mPrevalence: R/M  — fraction of records containing this word.
  ## For mMultiplicity: C/R — mean copies per supporting record.
  let word = encodeWord(s, start, m.pat.positions)
  if word < 0: return 0.0
  let (r, c) = m.getCell(word)
  if c >= m.rows[r].len: return 0.0
  case metric
  of mAbundance:
    result = float32(m.rows[r][c])
  of mPrevalence:
    if m.nRecords > 0 and m.supportRows.len > 0:
      result = float32(m.supportRows[r][c]) / float32(m.nRecords)
  of mMultiplicity:
    if m.supportRows.len > 0:
      let sup = m.supportRows[r][c]
      if sup > 0: result = float32(m.rows[r][c]) / float32(sup)

# ── binary I/O ──────────────────────────────────────────────────────

const MAGIC_V1 = "IMAGO\x01\x00\x00"   # v1: occurrence counts only
const MAGIC_V2 = "IMAGO\x02\x00\x00"   # v2: adds prevalence/nRecords
const MAGIC_V3 = "IMAGO\x03\x00\x00"   # v3: adds provenance (version, paths, composition)
const MAGIC    = MAGIC_V3

proc saveMatrix(m: Matrix; path: string) =
  let f = newFileStream(path, fmWrite)
  if f == nil: raise newException(IOError, "Cannot write " & path)
  defer: f.close()
  var magicCopy = MAGIC
  f.writeData(addr magicCopy[0], magicCopy.len)
  f.write(m.validWindows)
  f.write(uint8 m.pat.def)
  f.write(uint8 m.pat.undef)
  f.write(uint8(if m.strand == Single: 0 else: 1))
  for pos in m.pat.positions: f.write(uint8 pos)
  f.write(uint8 0xFF)      # position-list terminator
  for row in m.rows:
    f.write(uint32 row.len)
    for c in row: f.write(c)
  # v2 extensions: prevalence data
  f.write(uint8(ord(m.countMode)))
  f.write(m.nRecords)
  let hasSup = uint8(if m.supportRows.len > 0: 1 else: 0)
  f.write(hasSup)
  if hasSup == 1:
    for row in m.supportRows:
      f.write(uint32 row.len)
      for c in row: f.write(c)
  # v3 extensions: provenance
  let ver = m.imagoVersion
  f.write(uint8 ver.len)
  if ver.len > 0: f.writeData(ver[0].unsafeAddr, ver.len)
  f.write(uint32 m.inputPaths.len)
  for p in m.inputPaths:
    f.write(uint16 p.len)
    if p.len > 0: f.writeData(p[0].unsafeAddr, p.len)
  for bc in m.baseCounts: f.write(bc)

proc loadMatrix(path: string): Matrix =
  let f = newFileStream(path, fmRead)
  if f == nil: raise newException(IOError, "Cannot open " & path)
  defer: f.close()
  var magic = newString(MAGIC_V1.len)
  if f.readData(addr magic[0], MAGIC_V1.len) != MAGIC_V1.len:
    raise newException(IOError, "Not an imago matrix file: " & path)
  let isV3 = magic == MAGIC_V3
  let isV2 = isV3 or magic == MAGIC_V2
  if not isV2 and magic != MAGIC_V1:
    raise newException(IOError, "Not an imago matrix file: " & path)
  new result
  result.validWindows = f.readInt64()
  let def    = int f.readUint8()
  let undef  = int f.readUint8()
  result.strand = if f.readUint8() == 0: Single else: Double
  result.pat.def = def; result.pat.undef = undef
  while true:
    let b = f.readUint8()
    if b == 0xFF: break
    result.pat.positions.add(int b)
  let half = def div 2
  result.dim     = 1 shl (2 * half)
  result.revcomp = buildRcTable(half)
  result.rows    = newSeq[seq[uint32]](result.dim)
  for r in 0 ..< result.dim:
    let cols = int f.readUint32()
    result.rows[r] = newSeq[uint32](cols)
    for c in 0 ..< cols: result.rows[r][c] = f.readUint32()
  if isV2:
    result.countMode = CountMode(int f.readUint8())
    result.nRecords  = f.readInt64()
    if f.readUint8() == 1:
      result.supportRows = newSeq[seq[uint32]](result.dim)
      for r in 0 ..< result.dim:
        let cols = int f.readUint32()
        result.supportRows[r] = newSeq[uint32](cols)
        for c in 0 ..< cols: result.supportRows[r][c] = f.readUint32()
  else:
    result.countMode = cmOccurrences
  if isV3:
    let vlen = int f.readUint8()
    if vlen > 0:
      result.imagoVersion = newString(vlen)
      discard f.readData(result.imagoVersion[0].addr, vlen)
    let nPaths = int f.readUint32()
    for _ in 0 ..< nPaths:
      let plen = int f.readUint16()
      var p = newString(plen)
      if plen > 0: discard f.readData(p[0].addr, plen)
      result.inputPaths.add(p)
    for i in 0 ..< 5: result.baseCounts[i] = f.readInt64()

# ══════════════════════════════════════════════════════════════════════
# Image vector I/O
# ══════════════════════════════════════════════════════════════════════

proc writeFloat(v: seq[float32]; path: string) =
  let f = newFileStream(path, fmWrite)
  defer: f.close()
  for x in v: f.write(x)

proc readFloatVec(path: string): seq[float32] =
  let f = newFileStream(path, fmRead)
  if f == nil: raise newException(IOError, "Cannot open " & path)
  defer: f.close()
  while not f.atEnd: result.add(f.readFloat32())

proc writeTsv(v: seq[float32]; seqName, path: string) =
  let f = open(path, fmWrite)
  defer: f.close()
  f.writeLine("pos\t" & seqName)
  for i, x in v: f.writeLine(&"{i}\t{x:.8g}")

proc writeBedGraph(v: seq[float32]; seqName, chrom, path: string) =
  let f = open(path, fmWrite)
  defer: f.close()
  f.writeLine(&"track type=bedGraph name=\"{seqName}\" description=\"imago\"")
  for i, x in v:
    if x != 0.0: f.writeLine(&"{chrom}\t{i}\t{i+1}\t{x:.6g}")

proc movingAvg(v: seq[float32]; window: int): seq[float32] =
  if window <= 1: return v
  result = newSeq[float32](v.len)
  let half = window div 2
  var runSum = 0.0'f32
  for i in 0 ..< min(window, v.len): runSum += v[i]
  for i in 0 .. v.len - window:
    result[i + half] = runSum / float32(window)
    if i + window < v.len:
      runSum += v[i + window]
      runSum -= v[i]

# ══════════════════════════════════════════════════════════════════════
# Terminal helpers
# ══════════════════════════════════════════════════════════════════════

proc tick(msg: string) =
  if isatty(stderr):
    stderr.write("\r\e[2K" & msg)
    stderr.flushFile()

proc clearTick() =
  if isatty(stderr): stderr.write("\r\e[2K"); stderr.flushFile()

proc logInfo(msg: string) = stderr.writeLine("\e[32m•\e[0m " & msg)
proc logWarn(msg: string) = stderr.writeLine("\e[33m!\e[0m " & msg)

template die(msg: string) =
  stderr.writeLine("\e[31m✗\e[0m " & msg); quit(1)

# ══════════════════════════════════════════════════════════════════════
# Shared helpers
# ══════════════════════════════════════════════════════════════════════

proc resolvePats(def, undef, maxUndef, maxPat: int; locked: bool;
                 patFile: string): seq[Pattern] =
  if patFile.len > 0:
    result = loadPatternFile(patFile)
    if result.len == 0: die("No patterns found in " & patFile)
  elif maxUndef >= 0:
    result = toSeq(genPatternsSweep(def, maxUndef, locked, maxPat))
    if result.len == 0: die("No patterns generated. Check --def/--max-undef.")
  else:
    result = toSeq(genPatterns(def, undef, locked, maxPat))
    if result.len == 0: die("No patterns generated. Check --def/--undef.")

proc resolveStrand(s: string): StrandMode =
  case s.toLower
  of "single": Single
  of "double": Double
  else: die("--strand must be 'single' or 'double'")

type OutFmt = enum ofFloat = "float", ofTsv = "tsv", ofBedGraph = "bedgraph"

proc resolveOutFmt(s: string): OutFmt =
  case s.toLower
  of "float":    ofFloat
  of "tsv":      ofTsv
  of "bedgraph": ofBedGraph
  else: die("--out-fmt must be float, tsv, or bedgraph")

proc resolveCountMode(s: string): CountMode =
  case s.toLower
  of "occurrences": cmOccurrences
  of "presence":    cmPresence
  of "both":        cmBoth
  else: die("--count-mode must be occurrences, presence, or both")

proc resolveMetric(s: string): Metric =
  case s.toLower
  of "abundance":    mAbundance
  of "prevalence":   mPrevalence
  of "multiplicity": mMultiplicity
  else: die("--metric must be abundance, prevalence, or multiplicity")

func fmtExt(f: OutFmt): string =
  case f
  of ofFloat:    ".float"
  of ofTsv:      ".tsv"
  of ofBedGraph: ".bedgraph"

proc writeVec(v: seq[float32]; name, chrom, outDir: string; fmt: OutFmt) =
  let path = outDir / name & fmtExt(fmt)
  case fmt
  of ofFloat:    writeFloat(v, path)
  of ofTsv:      writeTsv(v, name, path)
  of ofBedGraph: writeBedGraph(v, name, chrom, path)

proc scoreSeq(s: string; matrices: seq[Matrix]; normalize: bool;
              metric: Metric = mAbundance;
              logScale: bool = false;
              minPrev: float32 = 0.0): seq[float32] =
  ## Score sequence s against all matrices, returning a per-position vector.
  ##
  ## Each position receives the mean score across patterns.  For abundance,
  ## scores are normalised as count/validWindows before averaging.  With
  ## --log-scale the per-pattern value is mapped through
  ## log2(1 + 1_000_000 * normalised_freq) so that rare and common words
  ## occupy a comparable dynamic range in genome-browser tracks.
  ##
  ## --min-prevalence filters words that appear in fewer than the given
  ## fraction of corpus records; requires matrices built with
  ## --count-mode presence or both.
  result = newSeq[float32](s.len)
  for m in matrices:
    let plen = m.pat.patLen
    if s.len < plen: continue
    let half = plen div 2
    let hasSupport = minPrev > 0.0 and m.supportRows.len > 0 and m.nRecords > 0
    for start in 0 .. s.len - plen:
      # Min-prevalence gate: skip word if it is too rare in the corpus.
      if hasSupport:
        let word = encodeWord(s, start, m.pat.positions)
        if word >= 0:
          let (r, c) = m.getCell(word)
          if c < m.supportRows[r].len:
            let prev = float32(m.supportRows[r][c]) / float32(m.nRecords)
            if prev < minPrev: continue
      let raw = case metric
        of mAbundance:
          let norm = if normalize and m.validWindows > 0:
                       float32(m.validWindows) else: 1.0'f32
          m.queryWord(s, start) / norm
        else:
          queryMetric(m, s, start, metric)
      let val = if logScale: log2(1.0'f32 + 1_000_000.0'f32 * raw)
                else: raw
      result[start + half] += val
  let nPat = float32(matrices.len)
  for x in result.mitems: x /= nPat

# ══════════════════════════════════════════════════════════════════════
# Parallel worker state
#
# gSharedSeqs is set by the main thread before awaitAll and is read-only
# during the parallel phase.  gRunMatrices is pre-sized before awaitAll;
# each worker writes to its own index slot — no overlap, no locks needed.
# Both are cleared after awaitAll.  Safe with ORC (atomic ref counts).
# ══════════════════════════════════════════════════════════════════════

var gSharedSeqs   {.global.}: seq[string]
var gRunMatrices  {.global.}: seq[Matrix]
var gInputPaths   {.global.}: seq[string]

proc buildWorker(patStr: string; strandDouble: bool; outDir: string;
                 cm: int) {.gcsafe.} =
  ## Build one pattern's frequency matrix from gSharedSeqs, save to disk.
  let pat = parsePattern(patStr)
  let sm  = if strandDouble: Double else: Single
  let m   = newMatrix(pat, sm, CountMode(cm))
  {.cast(gcsafe).}:
    for s in gSharedSeqs: m.countSeq(s)
    m.inputPaths = gInputPaths
  m.saveMatrix(outDir / patStr & ".imago")

proc countWorker(idx: int; patStr: string; strandDouble: bool;
                 cm: int) {.gcsafe.} =
  ## Count for one pattern into gRunMatrices[idx] (for the 'run' pipeline).
  let pat = parsePattern(patStr)
  let sm  = if strandDouble: Double else: Single
  let m   = newMatrix(pat, sm, CountMode(cm))
  {.cast(gcsafe).}:
    for s in gSharedSeqs: m.countSeq(s)
    m.inputPaths   = gInputPaths
    gRunMatrices[idx] = m

# ══════════════════════════════════════════════════════════════════════
# Subcommand: list
# ══════════════════════════════════════════════════════════════════════

proc list(
    def:     int    = 8,
    undef:   int    = 4,
    maxUndef: int   = -1,
    maxPat:  int    = 0,
    locked:  bool   = true,
    patFile: string = "",
    lengths: bool   = false,
) =
  ## List spaced-word patterns (index TAB pattern).
  ##
  ## Patterns are reverse-symmetric: each has the same structure as its
  ## reverse complement, so double-strand counting needs no deduplication.
  ## --def must be a positive even integer; --undef may be any non-negative
  ## integer (odd values produce odd-total-length patterns such as OOO-OOO).
  ##
  ## Use --max-undef to sweep across all gap sizes from 0 to that value,
  ## producing the full ensemble including the contiguous k-mer (undef=0).
  ##
  ## Examples:
  ##   imago list --def 6 --undef 6              # 10 patterns at undef=6
  ##   imago list --def 6 --max-undef 6          # all 24 patterns, undef 0..6
  ##   imago list --def 6 --undef 1              # just OOO-OOO
  ##   imago list --def 8 --undef 4 --max-pat 5  # first 5 patterns
  ##   imago list --pat-file listpatt            # load from file

  if patFile.len > 0:
    for i, p in loadPatternFile(patFile):
      if lengths: echo &"{i}\t{p.patString}\t{p.patLen}"
      else:       echo &"{i}\t{p.patString}"
    return

  var i = 0
  let iter = if maxUndef >= 0:
    toSeq(genPatternsSweep(def, maxUndef, locked, maxPat))
  else:
    toSeq(genPatterns(def, undef, locked, maxPat))
  for p in iter:
    if lengths: echo &"{i}\t{p.patString}\t{p.patLen}"
    else:       echo &"{i}\t{p.patString}"
    i.inc

# ══════════════════════════════════════════════════════════════════════
# Corpus subsampling helper
# ══════════════════════════════════════════════════════════════════════

proc subsampleSeqs(seqs: var seq[string]; maxSeqs: int; seed: int) =
  ## Randomly subsample seqs in-place to at most maxSeqs entries.
  ## seed=0 uses the current wall-clock time (non-reproducible).
  if maxSeqs <= 0 or seqs.len <= maxSeqs: return
  let effectiveSeed = if seed != 0: seed else: int(getTime().toUnix)
  var rng = initRand(effectiveSeed)
  rng.shuffle(seqs)
  seqs.setLen(maxSeqs)
  logInfo(&"Subsampled corpus to {maxSeqs} sequences (seed={effectiveSeed})")

# ══════════════════════════════════════════════════════════════════════
# Subcommand: count
# ══════════════════════════════════════════════════════════════════════

proc build(
    inputs:    seq[string],
    outDir:    string = "matrices",
    def:       int    = 8,
    undef:     int    = 4,
    maxUndef:  int    = -1,
    maxPat:    int    = 0,
    locked:    bool   = true,
    strand:    string = "single",
    patFile:   string = "",
    countMode: string = "occurrences",
    maxSeqs:   int    = 0,
    seed:      int64  = 0,
    jobs:      int    = 0,
    verbose:   bool   = false,
) =
  ## Build spaced-word frequency matrices from FASTA/FASTQ files.
  ##
  ## Sequences are loaded into memory once, then all patterns are counted
  ## in parallel (one thread per pattern, up to --jobs or the compile-time
  ## thread pool size).  Use --jobs 1 for sequential/debug mode.
  ## Override pool size at compile time: nim c -d:ThreadPoolSize=16 …
  ##
  ## --max-seqs N randomly subsamples the corpus to N sequences before
  ## counting.  --seed S makes the selection reproducible (seed=0 uses
  ## wall-clock time).
  ##
  ## Matrices are saved to <out-dir>/<pattern>.imago.
  ##
  ## Examples:
  ##   imago build genome.fa --def 6 --undef 6
  ##   imago build a.fa b.fa --strand double --out-dir mat/
  ##   imago build reads.fa --max-seqs 10000 --seed 42

  if inputs.len == 0: die("No input files.")
  let sm   = resolveStrand(strand)
  let cm   = resolveCountMode(countMode)
  let pats = resolvePats(def, undef, maxUndef, maxPat, locked, patFile)
  createDir(outDir)

  # ── Phase 1: load all sequences once ──
  var nSeqs = 0
  tick("Loading sequences…")
  for inp in inputs:
    for rec in readFQ(inp):
      gSharedSeqs.add(rec.sequence)
      nSeqs.inc
  clearTick()
  subsampleSeqs(gSharedSeqs, maxSeqs, seed)
  nSeqs = gSharedSeqs.len
  gInputPaths = inputs
  let patDesc = if maxUndef >= 0: &"undef=0..{maxUndef}" else: &"undef={undef}"
  logInfo(&"{pats.len} pattern(s)  strand={strand}  def={def}  {patDesc}  seqs={nSeqs}")

  # ── Phase 2: parallel (or sequential) count + save ──
  let t0       = getTime()
  let useJobs  = if jobs > 0: jobs else: ThreadPoolSize
  let parallel = useJobs != 1 and pats.len > 1

  if parallel:
    logInfo(&"Building {pats.len} pattern(s) in parallel [pool≤{ThreadPoolSize} threads]…")
    var master = createMaster()
    master.awaitAll:
      for pat in pats:
        master.spawn buildWorker(pat.patString, sm == Double, outDir, ord(cm))
  else:
    for pi, pat in pats:
      logInfo(&"[{pi+1}/{pats.len}] {pat.patString}")
      let m = newMatrix(pat, sm, cm)
      for s in gSharedSeqs: m.countSeq(s)
      m.inputPaths = inputs
      m.saveMatrix(outDir / pat.patString & ".imago")
      if verbose: logInfo(&"  {m.validWindows} windows  → {outDir / pat.patString}.imago")

  gSharedSeqs = @[]
  gInputPaths = @[]

  let ms = (getTime() - t0).inMilliseconds
  logInfo(&"Done. {pats.len} matrices → {outDir}/  ({ms} ms, {ms div max(pats.len,1)} ms/pattern)")

# ══════════════════════════════════════════════════════════════════════
# Subcommand: score
# ══════════════════════════════════════════════════════════════════════

proc score(
    inputs:        seq[string],
    matrixDir:     string  = "matrices",
    outDir:        string  = "vectors",
    outFmt:        string  = "float",
    average:       int     = 0,
    chrom:         string  = "chr1",
    minLen:        int     = 0,
    normalize:     bool    = true,
    metric:        string  = "abundance",
    logScale:      bool    = false,
    minPrevalence: float   = 0.0,
    verbose:       bool    = false,
) =
  ## Score sequences against saved matrices → image vectors.
  ##
  ## For each sequence, position i of the output vector holds the
  ## mean normalised spaced-word frequency across all patterns centered
  ## at that position.  Abundance scores are divided by the corpus
  ## validWindows count so that all patterns are on a comparable scale.
  ##
  ## --log-scale applies log2(1 + 1_000_000 × freq) per pattern before
  ## averaging, compressing the dynamic range for genome-browser tracks.
  ##
  ## --min-prevalence N (0–1) suppresses words that appear in fewer than
  ## fraction N of corpus records; requires --count-mode presence or both.
  ##
  ## Output formats:
  ##   float    — raw binary float32 (DNAC-compatible, default)
  ##   tsv      — tab-separated position/value table
  ##   bedgraph — UCSC bedGraph for genome browsers
  ##
  ## Examples:
  ##   imago score --inputs query.fa --matrix-dir mat/ --out-fmt tsv
  ##   imago score --inputs genome.fa --out-fmt bedgraph --chrom chr4 --log-scale
  ##   imago score --inputs genome.fa --min-prevalence 0.01 --out-fmt bedgraph

  if inputs.len == 0: die("No input files.")
  var matPaths: seq[string]
  for f in walkFiles(matrixDir / "*.imago"): matPaths.add(f)
  if matPaths.len == 0: die("No .imago matrices in " & matrixDir)

  logInfo(&"Loading {matPaths.len} matrix file(s)…")
  var matrices: seq[Matrix]
  for mp in matPaths: matrices.add(loadMatrix(mp))

  let fmt = resolveOutFmt(outFmt)
  let met = resolveMetric(metric)
  createDir(outDir)

  if met != mAbundance:
    for m in matrices:
      if m.supportRows.len == 0:
        logWarn("--metric=" & metric & " requested but matrices have no prevalence data; rebuild with --count-mode presence or both")
        break
  if minPrevalence > 0.0:
    for m in matrices:
      if m.supportRows.len == 0:
        logWarn("--min-prevalence requested but matrices have no support data; rebuild with --count-mode presence or both")
        break

  let minPrev = float32(minPrevalence)
  for inp in inputs:
    for rec in readFQ(inp):
      let name = rec.name.splitWhitespace()[0]
      let s    = rec.sequence
      if minLen > 0 and s.len < minLen:
        logWarn(&"skipping {name} (len={s.len} < --min-len={minLen})"); continue

      tick(&"scoring {name}  {s.len} bp  {matrices.len} patterns…")
      var v = scoreSeq(s, matrices, normalize, met, logScale, minPrev)
      if average > 1: v = movingAvg(v, average)
      writeVec(v, name, chrom, outDir, fmt)
      if verbose: logInfo(&"wrote {outDir / name & fmtExt(fmt)}")

  clearTick()

# ══════════════════════════════════════════════════════════════════════
# Subcommand: run  (count + score in one pass)
# ══════════════════════════════════════════════════════════════════════

proc run(
    inputs:        seq[string],
    outDir:        string  = "output",
    def:           int     = 8,
    undef:         int     = 4,
    maxUndef:      int     = -1,
    maxPat:        int     = 0,
    locked:        bool    = true,
    strand:        string  = "single",
    patFile:       string  = "",
    countMode:     string  = "occurrences",
    outFmt:        string  = "float",
    average:       int     = 0,
    chrom:         string  = "chr1",
    normalize:     bool    = true,
    metric:        string  = "abundance",
    logScale:      bool    = false,
    minPrevalence: float   = 0.0,
    maxSeqs:       int     = 0,
    seed:          int     = 0,
    jobs:          int     = 0,
    verbose:       bool    = false,
) =
  ## Combined count + score pipeline (no intermediate matrix files).
  ##
  ## Sequences are loaded into memory once; all patterns are counted in
  ## parallel (phase 1), then sequences are scored against the resulting
  ## matrices (phase 2).  Use --jobs 1 for sequential/debug mode.
  ##
  ## Examples:
  ##   imago run corpus.fa --def 6 --undef 6 --out-fmt tsv
  ##   imago run corpus.fa --def 12 --max-undef 6 --log-scale --out-fmt bedgraph
  ##   imago run corpus.fa --max-seqs 5000 --seed 42 --def 10 --undef 4

  if inputs.len == 0: die("No input files.")
  let sm   = resolveStrand(strand)
  let cm   = resolveCountMode(countMode)
  let pats = resolvePats(def, undef, maxUndef, maxPat, locked, patFile)
  let fmt  = resolveOutFmt(outFmt)
  let met  = resolveMetric(metric)
  createDir(outDir)

  # ── Phase 1: load sequences ──
  var nSeqs = 0
  tick("Loading sequences…")
  for inp in inputs:
    for rec in readFQ(inp):
      gSharedSeqs.add(rec.sequence)
      nSeqs.inc
  clearTick()
  subsampleSeqs(gSharedSeqs, maxSeqs, seed)
  nSeqs = gSharedSeqs.len
  gInputPaths = inputs
  logInfo(&"{pats.len} pattern(s)  strand={strand}  out-fmt={outFmt}  seqs={nSeqs}")

  # ── Phase 2: parallel count ──
  let t0       = getTime()
  let useJobs  = if jobs > 0: jobs else: ThreadPoolSize
  let parallel = useJobs != 1 and pats.len > 1

  gRunMatrices = newSeq[Matrix](pats.len)

  logInfo("Phase 1/2: counting" & (if parallel: &" [pool≤{ThreadPoolSize} threads]" else: "") & "…")
  if parallel:
    var master = createMaster()
    master.awaitAll:
      for i, pat in pats:
        master.spawn countWorker(i, pat.patString, sm == Double, ord(cm))
  else:
    for i, pat in pats:
      let m = newMatrix(pat, sm, cm)
      for s in gSharedSeqs: m.countSeq(s)
      m.inputPaths = inputs
      gRunMatrices[i] = m

  gSharedSeqs = @[]
  gInputPaths = @[]
  let countMs = (getTime() - t0).inMilliseconds
  logInfo(&"  {nSeqs} sequences counted in {countMs} ms")

  # ── Phase 3: score ──
  logInfo("Phase 2/2: scoring…")
  if met != mAbundance:
    for m in gRunMatrices:
      if m.supportRows.len == 0:
        logWarn("--metric=" & metric & " requested but matrices have no prevalence data; rebuild with --count-mode presence or both")
        break
  if minPrevalence > 0.0:
    for m in gRunMatrices:
      if m.supportRows.len == 0:
        logWarn("--min-prevalence requested but matrices have no support data; rebuild with --count-mode presence or both")
        break
  let minPrev = float32(minPrevalence)
  for inp in inputs:
    for rec in readFQ(inp):
      let name = rec.name.splitWhitespace()[0]
      tick(&"  {name}  {rec.sequence.len} bp")
      var v = scoreSeq(rec.sequence, gRunMatrices, normalize, met, logScale, minPrev)
      if average > 1: v = movingAvg(v, average)
      writeVec(v, name, chrom, outDir, fmt)
      if verbose: logInfo(&"  → {outDir / name & fmtExt(fmt)}")

  gRunMatrices = @[]
  clearTick()
  let totalMs = (getTime() - t0).inMilliseconds
  logInfo(&"Done. {totalMs} ms total")

# ══════════════════════════════════════════════════════════════════════
# Subcommand: info
# ══════════════════════════════════════════════════════════════════════

proc info(files: seq[string]) =
  ## Show metadata stored in one or more .imago matrix files.
  ##
  ## Example:
  ##   imago info matrices/*.imago

  if files.len == 0: die("Pass .imago paths as arguments.")
  for path in files:
    try:
      let m = loadMatrix(path)
      echo &"{path}"
      echo &"  pattern      : {m.pat.patString}"
      echo &"  def / undef  : {m.pat.def} / {m.pat.undef}"
      echo &"  total length : {m.pat.patLen}"
      echo &"  strand       : {m.strand}"
      echo &"  valid windows: {m.validWindows}"
      echo &"  records      : {m.nRecords}"
      echo &"  count mode   : {m.countMode}"
      echo &"  prevalence   : " & (if m.supportRows.len > 0: "yes" else: "no")
      echo &"  matrix dim   : {m.dim} × {m.dim}  (4^{m.pat.def div 2})"
      echo &"  row storage  : " &
        (if m.strand == Single: "square (single-strand)"
         else: "triangular (double-strand, ≈half size)")
      let ver = if m.imagoVersion.len > 0: m.imagoVersion else: "unknown (v1/v2)"
      echo &"  imago ver    : {ver}"
      if m.inputPaths.len > 0:
        echo  "  input paths  : " & m.inputPaths.join(", ")
      let total = m.baseCounts[0] + m.baseCounts[1] + m.baseCounts[2] +
                  m.baseCounts[3] + m.baseCounts[4]
      if total > 0:
        let gc = float(m.baseCounts[1] + m.baseCounts[2]) / float(total) * 100.0
        echo &"  composition  : A={m.baseCounts[0]}  C={m.baseCounts[1]}" &
             &"  G={m.baseCounts[2]}  T={m.baseCounts[3]}" &
             &"  other={m.baseCounts[4]}  GC={gc:.1f}%"
    except IOError as e:
      logWarn(&"{path}: {e.msg}")

# ══════════════════════════════════════════════════════════════════════
# Subcommand: extract
# ══════════════════════════════════════════════════════════════════════

proc regions(
    vectorFile: string = "",
    fastaFile:  string = "",
    threshold:  float  = 0.5,
    minLen:     int    = 50,
    gapMax:     int    = 5,
    edge:       int    = 0,
    purity:     float  = 80.0,
    mode:       string = "repeat",
    maskChar:   string = "N",
) =
  ## Find over-represented regions from an image vector.
  ##
  ## Reads a binary .float vector (-v) and the matching FASTA sequence (-f).
  ## Identifies stretches where values exceed --threshold, filters by
  ## --purity (% of high-score positions) and --min-len, then emits FASTA.
  ##
  ## Modes:
  ##   repeat — emit extracted regions as FASTA records   (default)
  ##   filter — mask regions with --mask-char (default N) and emit whole seq
  ##
  ## Example:
  ##   imago extract -v vectors/seq.float -f seq.fa --threshold 0.6 --mode repeat

  if vectorFile.len == 0: die("--vector-file / -v required.")
  if fastaFile.len  == 0: die("--fasta-file / -f required.")
  let mc = if maskChar.len > 0: maskChar[0] else: 'N'

  let vec = readFloatVec(vectorFile)
  if vec.len == 0: die("Empty vector file.")

  var seqName, sequence = ""
  for rec in readFQ(fastaFile):
    seqName  = rec.name.splitWhitespace()[0]
    sequence = rec.sequence
    break
  if sequence.len == 0: die("No sequence in " & fastaFile)

  let L = min(vec.len, sequence.len)
  if vec.len != sequence.len:
    logWarn(&"vector length {vec.len} ≠ sequence length {sequence.len}; using min={L}")

  type Region = tuple[a, b: int]
  var regions: seq[Region]
  var inHigh = false; var runStart, gapCount, hiCount, loCount = 0

  for i in 0 ..< L:
    if float(vec[i]) >= threshold:
      if not inHigh: inHigh = true; runStart = i; gapCount = 0
      hiCount.inc; gapCount = 0
    else:
      if inHigh:
        gapCount.inc; loCount.inc
        if gapCount > gapMax:
          let runEnd = i - gapCount
          let pct = if hiCount + loCount - gapCount > 0:
            100.0 * float(hiCount) / float(hiCount + loCount - gapCount) else: 0.0
          if runEnd - runStart >= minLen and pct >= purity:
            regions.add((max(0, runStart - edge), min(L, runEnd + edge)))
          inHigh = false; hiCount = 0; loCount = 0; gapCount = 0

  if inHigh:
    let pct = if hiCount + loCount > 0:
      100.0 * float(hiCount) / float(hiCount + loCount) else: 0.0
    if L - runStart >= minLen and pct >= purity:
      regions.add((max(0, runStart - edge), min(L, L + edge)))

  case mode.toLower
  of "repeat":
    for r in regions:
      echo &">{seqName}:{r.a}-{r.b}  len={r.b-r.a}"
      var i = r.a
      while i < r.b:
        echo sequence[i ..< min(i + 60, r.b)]
        i += 60
  of "filter":
    var masked = sequence[0 ..< L]
    for r in regions:
      for i in r.a ..< r.b: masked[i] = mc
    echo &">{seqName}  filtered={regions.len}_regions"
    var i = 0
    while i < masked.len:
      echo masked[i ..< min(i + 60, masked.len)]
      i += 60
  else:
    die("--mode must be 'repeat' or 'filter'")

  logInfo(&"{regions.len} region(s)  threshold={threshold}  min-len={minLen}")

# ══════════════════════════════════════════════════════════════════════
# Subcommand: poisson
# ══════════════════════════════════════════════════════════════════════

proc poisson(
    genomeLen: int64  = 0,
    def:       int    = 8,
    strand:    string = "single",
    steps:     int    = 50,
) =
  ## Print the theoretical Poisson distribution of spaced-word counts.
  ##
  ## λ = genome_length / 4^def          (single strand)
  ## λ = genome_length / (0.5 · 4^def)  (double strand — half the matrix)
  ##
  ## Useful for choosing --threshold for 'extract'.
  ##
  ## Example:
  ##   imago poisson --genome-len 119667750 --def 8 --strand double

  if genomeLen <= 0: die("--genome-len required (integer base-pair count).")
  let vocab  = float(1 shl (2 * def))  # 4^def
  let lambda = if strand.toLower == "double":
                 float(genomeLen) / (0.5 * vocab)
               else:
                 float(genomeLen) / vocab
  echo &"# genome={genomeLen}  def={def}  strand={strand}  λ={lambda:.4f}"
  echo "# k\t(k+1)/genome\tP(k)"
  var logFact = 0.0
  for k in 0 ..< steps:
    if k > 0: logFact += ln(float k)
    let logP = float(k) * ln(lambda) - lambda - logFact
    echo &"{k}\t{(float(k+1)/float(genomeLen)):.6e}\t{exp(logP):.6e}"

# ══════════════════════════════════════════════════════════════════════
# Subcommand: compare  (log-ratio of two matrix sets)
# ══════════════════════════════════════════════════════════════════════

proc compare(
    srcA:    string = "",
    srcB:    string = "",
    outDir:  string = "logratio",
    pseudo:  float  = 0.1,
    verbose: bool   = false,
) =
  ## Compute log-ratio matrices between two corpus matrix directories.
  ##
  ## For each matching .imago pattern in --src-a and --src-b, normalises
  ## each counter by its corpus window count, applies pseudocount smoothing
  ## (pseudo * max(fa, fb)), then writes log(fa/fb) as a new .imago matrix.
  ##
  ## Use this to compare a repeat-rich corpus against a unique-sequence
  ## corpus, then 'score' sequences with the resulting log-ratio matrices.
  ##
  ## Example:
  ##   imago compare --src-a repeats/ --src-b unique/ --out-dir logratio/

  if srcA.len == 0: die("--src-a required (directory of .imago matrices).")
  if srcB.len == 0: die("--src-b required (directory of .imago matrices).")
  createDir(outDir)

  var pathsA: seq[string]
  for f in walkFiles(srcA / "*.imago"): pathsA.add(f)
  if pathsA.len == 0: die("No .imago matrices in " & srcA)

  for pathA in pathsA:
    let name  = pathA.splitFile.name   # e.g. "OOO------OOO"
    let pathB = srcB / name & ".imago"
    if not fileExists(pathB):
      logWarn(&"no match for {name} in {srcB}, skipping"); continue

    let mA = loadMatrix(pathA)
    let mB = loadMatrix(pathB)
    if mA.pat.def != mB.pat.def or mA.strand != mB.strand:
      logWarn(&"{name}: incompatible metadata, skipping"); continue

    let normA = if mA.validWindows > 0: float(mA.validWindows) else: 1.0
    let normB = if mB.validWindows > 0: float(mB.validWindows) else: 1.0

    # Build a float32 log-ratio matrix stored as the 'A' matrix rows
    for r in 0 ..< mA.dim:
      for c in 0 ..< mA.rows[r].len:
        var fa = float(mA.rows[r][c]) / normA
        var fb = float(if c < mB.rows[r].len: mB.rows[r][c] else: 0'u32) / normB
        # Pseudocount smoothing: add pseudo * max(fa,fb) to each, with
        # a fixed floor of `pseudo` so that ln(fa/fb)=0 when both are
        # absent rather than producing ±inf.
        let ps   = pseudo * max(fa, fb)
        let floor = if ps > 0.0: ps else: pseudo
        fa += floor
        fb += floor
        mA.rows[r][c] = cast[uint32](float32(ln(fa / fb)))

    let outPath = outDir / name & ".imago"
    mA.saveMatrix(outPath)
    if verbose: logInfo(&"wrote {outPath}")

  logInfo("compare done.")

# ══════════════════════════════════════════════════════════════════════
# Subcommand: hist
# ══════════════════════════════════════════════════════════════════════

proc hist(
    vectorFile: string = "",
    bins:       int    = 20,
    maxVal:     float  = 1.0,
) =
  ## Print a histogram of values in a binary .float image vector.
  ##
  ## Useful for choosing a --threshold for 'extract'.
  ##
  ## Example:
  ##   imago hist -v vectors/seq.float --bins 30 --max-val 2.0

  if vectorFile.len == 0: die("--vector-file / -v required.")
  let vec = readFloatVec(vectorFile)
  if vec.len == 0: die("Empty vector.")
  if bins < 2: die("--bins must be ≥ 2.")

  let lo   = 0.0
  let hi   = maxVal
  let step = (hi - lo) / float(bins)
  var counts = newSeq[int](bins)
  var oob = 0

  for x in vec:
    let idx = int((float(x) - lo) / step)
    if idx < 0 or idx >= bins: oob.inc
    else: counts[idx].inc

  let total = vec.len
  echo &"# {vectorFile}  n={total}  bins={bins}  range=[{lo:.4g},{hi:.4g}]"
  echo "# bin_lo\tbin_hi\tcount\tfreq"
  for i, c in counts:
    let blo = lo + float(i) * step
    let bhi = blo + step
    echo &"{blo:.4g}\t{bhi:.4g}\t{c}\t{float(c)/float(total):.5f}"
  if oob > 0: logWarn(&"{oob} value(s) outside [0, {hi}] — increase --max-val")

# ══════════════════════════════════════════════════════════════════════
# Subcommand: estimate
# ══════════════════════════════════════════════════════════════════════

func estimateMatrixBytes(def: int; strand: StrandMode; cm: CountMode): int64 =
  ## Bytes for one matrix's storage (uint32 counters only; no overhead).
  ## Single-strand: dim^2 cells.  Double-strand: dim*(dim+1)/2 cells.
  ## cmBoth and cmPresence double the storage (occurrences + support rows).
  let dim   = int64(1) shl (2 * (def div 2))   # 4^(def/2)
  let cells = if strand == Single: dim * dim
              else: dim * (dim + 1) div 2
  let occBytes = cells * 4
  let supBytes = if cm != cmOccurrences: occBytes else: 0
  result = occBytes + supBytes

proc estimate(
    def:       int    = 8,
    undef:     int    = 4,
    maxUndef:  int    = -1,
    maxPat:    int    = 0,
    locked:    bool   = true,
    strand:    string = "single",
    countMode: string = "occurrences",
    genomeLen: int64  = 0,
) =
  ## Estimate memory requirements before building matrices.
  ##
  ## Prints: pattern count, oriented vocab size, bytes per matrix,
  ## total matrix memory, and (if --genome-len is given) the expected
  ## number of corpus hits per word under a uniform base model.
  ##
  ## Examples:
  ##   imago estimate --def 8 --max-undef 4
  ##   imago estimate --def 10 --undef 0 --strand double --genome-len 119667750

  let sm   = resolveStrand(strand)
  let cm   = resolveCountMode(countMode)
  let pats = resolvePats(def, undef, maxUndef, maxPat, locked, "")

  let dim       = int64(1) shl (2 * (def div 2))
  let vocab     = dim * dim                        # oriented words = 4^def
  let perPat    = estimateMatrixBytes(def, sm, cm)
  let totalMat  = perPat * int64(pats.len)

  proc fmtBytes(b: int64): string =
    if    b >= 1024*1024*1024: &"{float(b)/float(1024*1024*1024):.2f} GiB"
    elif  b >= 1024*1024:      &"{float(b)/float(1024*1024):.2f} MiB"
    elif  b >= 1024:           &"{float(b)/float(1024):.2f} KiB"
    else:                      &"{b} B"

  let strandNote = if sm == Double: " (triangular, ≈half)" else: " (square)"
  let cmNote     = if cm != cmOccurrences: " × 2 (+" & $cm & ")" else: ""
  echo &"# def={def}  strand={strand}  count-mode={countMode}  patterns={pats.len}"
  echo &"#"
  echo &"# oriented words (vocab)  : {vocab}"
  echo &"# matrix dim              : {dim} × {dim}"
  echo &"# bytes per matrix        : {fmtBytes(perPat)}{strandNote}{cmNote}"
  echo &"# total ({pats.len} patterns)       : {fmtBytes(totalMat)}"
  if genomeLen > 0:
    let denom = if sm == Double: float(vocab) / 2.0 else: float(vocab)
    let expected = float(genomeLen) / denom
    echo &"# expected hits/word      : {expected:.1f}  (genome={genomeLen} bp)"
  echo &"#"
  echo "# pattern\tbytes_per_matrix"
  for p in pats:
    let pb = estimateMatrixBytes(p.def, sm, cm)
    echo &"{p.patString}\t{fmtBytes(pb)}"

# ══════════════════════════════════════════════════════════════════════
# Subcommand: words  (decode matrix cells → ranked word table)
# ══════════════════════════════════════════════════════════════════════

const BASE_CHARS = ['A', 'C', 'G', 'T']

func decodeWordInt(pat: Pattern; word: int): string =
  ## Decode a word integer to its full-length pattern string (gaps as '-').
  ## Bases are stored MSB-first in the order of pat.positions.
  let plen = pat.patLen
  result = newString(plen)
  for i in 0 ..< plen: result[i] = '-'
  var w = word
  for i in countdown(pat.def - 1, 0):
    result[pat.positions[i]] = BASE_CHARS[w and 3]
    w = w shr 2

func cellToWord(m: Matrix; row, col: int): int =
  ## Reconstruct the canonical word integer from a matrix (row, col).
  let half = m.pat.def div 2
  if m.strand == Single:
    (row shl (2 * half)) or col   # row=hi-half, col=lo-half
  else:
    (col shl (2 * half)) or row   # row=lo-half, col=hi-half of canonical

func rcOfWord(m: Matrix; word: int): int =
  ## Reverse-complement of a word integer using the matrix's revcomp table.
  let half = m.pat.def div 2
  let mask = (1 shl (2 * half)) - 1
  let lo   = word and mask
  let hi   = (word shr (2 * half)) and mask
  (m.revcomp[lo] shl (2 * half)) or m.revcomp[hi]

type WordRow = object
  pattern:    string
  word:       string   ## defined positions only (gaps shown as '-')
  rcWord:     string   ## RC partner (empty when not requested or palindrome)
  count:      uint32   ## raw counter value (or float32 bits for log-ratio)
  freq:       float64  ## count / validWindows  (NaN for log-ratio matrices)
  prevalence: float64  ## supportRows / nRecords (NaN if unavailable)
  score:      float64  ## sort key: freq for raw, log-ratio value for compare output

proc collectWords(m: Matrix; logRatio: bool; minScore: float;
                  minPrev: float; expandRc: bool): seq[WordRow] =
  let norm       = if m.validWindows > 0: float(m.validWindows) else: 1.0
  let hasSupport = m.supportRows.len > 0 and m.nRecords > 0
  for r in 0 ..< m.dim:
    for c in 0 ..< m.rows[r].len:
      let raw = m.rows[r][c]
      let score = if logRatio:
                    float(cast[float32](raw))
                  else:
                    float(raw) / norm
      if score < minScore: continue
      let prev = if hasSupport:
                   float(m.supportRows[r][c]) / float(m.nRecords)
                 else: 0.0
      if minPrev > 0.0 and hasSupport and prev < minPrev: continue
      let word    = cellToWord(m, r, c)
      let wordStr = decodeWordInt(m.pat, word)
      let rcInt   = rcOfWord(m, word)
      let rcStr   = if expandRc and rcInt != word: decodeWordInt(m.pat, rcInt) else: ""
      result.add WordRow(
        pattern:    m.pat.patString,
        word:       wordStr,
        rcWord:     rcStr,
        count:      raw,
        freq:       if logRatio: NaN else: float(raw) / norm,
        prevalence: if hasSupport: prev else: NaN,
        score:      score,
      )

proc words(
    files:     seq[string],
    top:       int   = 0,
    minScore:  float = 0.0,
    minPrev:   float = 0.0,
    logRatio:  bool  = false,
    expandRc:  bool  = false,
    noHeader:  bool  = false,
) =
  ## Decode matrix cells to DNA words and emit a ranked TSV table.
  ##
  ## Each row represents one canonical spaced word with its count,
  ## frequency (count / corpus windows), and prevalence (fraction of
  ## corpus records containing the word, if the matrix was built with
  ## --count-mode presence or both).
  ##
  ## For log-ratio matrices produced by 'compare', pass --log-ratio so
  ## that cell values are interpreted as float32 instead of uint32.
  ## Positive log-ratio = enriched in src-a; negative = enriched in src-b.
  ##
  ## Files can be individual .imago paths or directories; directories are
  ## expanded to all *.imago files within them.
  ##
  ## Examples:
  ##   imago words matrices/
  ##   imago words matrices/ --top 20 --min-score 0.001
  ##   imago words logratio/ --log-ratio --top 50 --min-score 1.0
  ##   imago words mat.imago --expand-rc --min-prev 0.1

  if files.len == 0: die("Pass .imago paths or directories as arguments.")

  # Expand directories to individual .imago paths.
  var paths: seq[string]
  for f in files:
    if dirExists(f):
      for p in walkFiles(f / "*.imago"): paths.add(p)
    elif fileExists(f):
      paths.add(f)
    else:
      logWarn(&"not found: {f}")
  if paths.len == 0: die("No .imago files found.")

  # Collect and sort all word rows.
  var rows: seq[WordRow]
  for path in paths:
    let m = loadMatrix(path)
    rows.add collectWords(m, logRatio, minScore, minPrev, expandRc)

  rows.sort(proc(a, b: WordRow): int =
    cmp(b.score, a.score))   # descending

  if top > 0 and rows.len > top: rows.setLen(top)

  # Emit TSV.
  let hasRc   = expandRc
  let hasFreq = not logRatio
  let hasPrev = rows.anyIt(not isNaN(it.prevalence))
  if not noHeader:
    var hdr = "pattern\tword"
    if hasRc:   hdr &= "\trc_word"
    if logRatio: hdr &= "\tlog_ratio"
    else:        hdr &= "\tcount\tfreq"
    if hasPrev: hdr &= "\tprevalence"
    echo hdr
  for row in rows:
    var line = &"{row.pattern}\t{row.word}"
    if hasRc:    line &= &"\t{row.rcWord}"
    if logRatio: line &= &"\t{row.score:.6g}"
    else:        line &= &"\t{row.count}\t{row.freq:.8g}"
    if hasPrev:
      if isNaN(row.prevalence): line &= "\t."
      else:                     line &= &"\t{row.prevalence:.6g}"
    echo line

# ══════════════════════════════════════════════════════════════════════
# Entry point
# ══════════════════════════════════════════════════════════════════════

when isMainModule and not defined(imagoTest):
  dispatchMulti(
    [list,     doc = "Enumerate reverse-symmetric spaced-word patterns"],
    [build,    doc = "Build frequency matrices from FASTA/FASTQ corpus"],
    [score,    doc = "Score sequences → image vectors using saved matrices"],
    [run,      doc = "Combined count + score pipeline (in-memory matrices)"],
    [info,     doc = "Show metadata of .imago matrix files"],
    [estimate, doc = "Estimate memory requirements before building"],
    [regions,  doc = "Find over-represented regions from image vectors"],
    [compare,  doc = "Log-ratio comparison of two matrix sets"],
    [words,    doc = "Decode matrix cells → ranked word table (TSV)"],
    [hist,     doc = "Histogram of image-vector values"],
    [poisson,  doc = "Theoretical Poisson word-count distribution"],
  )
