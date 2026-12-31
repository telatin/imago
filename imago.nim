## imago — spaced-word image vectors for DNA sequences
## v0.4.2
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

import std/[strutils, strformat, math, streams, sequtils, sets, tables, os, terminal, times, random, algorithm]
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

const IMAGO_VERSION = "0.4.2"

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
    ## v4
    isLogRatio:   bool              ## cell values are float32 bit-patterns (from compare)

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
  if c < m.rows[r].len:
    if m.isLogRatio: cast[float32](m.rows[r][c])
    else:            float32(m.rows[r][c])
  else: 0.0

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
const MAGIC_V4 = "IMAGO\x04\x00\x00"   # v4: adds isLogRatio flag (cells are float32 bit-patterns)
const MAGIC    = MAGIC_V4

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
  # v4 extension: isLogRatio flag
  f.write(uint8(if m.isLogRatio: 1 else: 0))

proc loadMatrix(path: string): Matrix =
  let f = newFileStream(path, fmRead)
  if f == nil: raise newException(IOError, "Cannot open " & path)
  defer: f.close()
  var magic = newString(MAGIC_V1.len)
  if f.readData(addr magic[0], MAGIC_V1.len) != MAGIC_V1.len:
    raise newException(IOError, "Not an imago matrix file: " & path)
  let isV4 = magic == MAGIC_V4
  let isV3 = isV4 or magic == MAGIC_V3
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
  if isV4:
    result.isLogRatio = f.readUint8() != 0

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
  let trackName = seqName.replace('"', '\'')
  f.writeLine(&"track type=bedGraph name=\"{trackName}\" description=\"imago\"")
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

when defined(imagoTest):
  type ImagoDieError = object of CatchableError
  template die(msg: string) =
    raise newException(ImagoDieError, msg)
else:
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

func safeSeqName(name: string; fallback = "seq"): string =
  ## Sanitize a record name for use as an output file name.  Path separators
  ## and control characters become '_', so the result can never escape the
  ## output directory; empty / "." / ".." names use `fallback`.
  result = newStringOfCap(name.len)
  for c in name:
    if c in {'/', '\\'} or ord(c) < 32 or ord(c) == 127: result.add('_')
    else: result.add(c)
  if result.len == 0 or result == "." or result == "..": result = fallback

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
    # Log-ratio matrices: cells are float32 bit-patterns; skip normalization
    # and prevalence gating (no support data in a compare output).
    let hasSupport = not m.isLogRatio and
                     minPrev > 0.0 and m.supportRows.len > 0 and m.nRecords > 0
    for start in 0 .. s.len - plen:
      # Min-prevalence gate: skip word if it is too rare in the corpus.
      if hasSupport:
        let word = encodeWord(s, start, m.pat.positions)
        if word >= 0:
          let (r, c) = m.getCell(word)
          if c < m.supportRows[r].len:
            let prev = float32(m.supportRows[r][c]) / float32(m.nRecords)
            if prev < minPrev: continue
      let raw = if m.isLogRatio:
                  m.queryWord(s, start)   # already a float32 log-ratio value
                else:
                  case metric
                  of mAbundance:
                    let norm = if normalize and m.validWindows > 0:
                                 float32(m.validWindows) else: 1.0'f32
                    m.queryWord(s, start) / norm
                  else:
                    queryMetric(m, s, start, metric)
      let val = if logScale and not m.isLogRatio:
                  log2(1.0'f32 + 1_000_000.0'f32 * raw)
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
    logInfo(&"Building {pats.len} pattern(s) in parallel [≤{useJobs} concurrent]…")
    var i = 0
    while i < pats.len:
      let batchEnd = min(i + useJobs, pats.len)
      var master = createMaster()
      master.awaitAll:
        for j in i ..< batchEnd:
          master.spawn buildWorker(pats[j].patString, sm == Double, outDir, ord(cm))
      i = batchEnd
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
      let name = safeSeqName(rec.name.splitWhitespace()[0])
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

  logInfo("Phase 1/2: counting" & (if parallel: &" [≤{useJobs} concurrent]" else: "") & "…")
  if parallel:
    var i = 0
    while i < pats.len:
      let batchEnd = min(i + useJobs, pats.len)
      var master = createMaster()
      master.awaitAll:
        for j in i ..< batchEnd:
          master.spawn countWorker(j, pats[j].patString, sm == Double, ord(cm))
      i = batchEnd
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
      let name = safeSeqName(rec.name.splitWhitespace()[0])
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
      if m.isLogRatio: echo  "  log-ratio    : yes (cells are float32 log-ratio values)"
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

    # Build a float32 log-ratio matrix; store bit-patterns in the uint32 slots.
    # The isLogRatio flag in the saved file tells all readers to interpret cells
    # as cast[float32](raw) rather than as plain counts.
    for r in 0 ..< mA.dim:
      for c in 0 ..< mA.rows[r].len:
        var fa = float(mA.rows[r][c]) / normA
        var fb = float(if c < mB.rows[r].len: mB.rows[r][c] else: 0'u32) / normB
        # Pseudocount smoothing: add pseudo * max(fa,fb) to each, with
        # a fixed floor of `pseudo` so that ln(fa/fb)=0 when both are
        # absent rather than producing ±inf.
        let ps    = pseudo * max(fa, fb)
        let floor = if ps > 0.0: ps else: pseudo
        fa += floor
        fb += floor
        mA.rows[r][c] = cast[uint32](float32(ln(fa / fb)))
    mA.isLogRatio = true
    # Corpus-A prevalence/provenance does not apply to a log-ratio matrix.
    # Drop support data so readers cannot report misleading prevalence, and
    # record both source directories as provenance.
    mA.supportRows = @[]
    mA.nRecords    = 0
    mA.countMode   = cmOccurrences
    mA.baseCounts  = [0'i64, 0, 0, 0, 0]
    mA.inputPaths  = @[srcA, srcB]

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
  wordInt:    int      ## canonical word integer (used internally for positions scan)
  matIdx:     int      ## index into loaded matrices (used internally for positions scan)

proc collectWords(m: Matrix; logRatio: bool; minScore: float;
                  minPrev: float; expandRc: bool; matIdx: int = 0): seq[WordRow] =
  let isLR       = m.isLogRatio or logRatio   # flag takes precedence; flag is for v4+
  let norm       = if m.validWindows > 0: float(m.validWindows) else: 1.0
  let hasSupport = not isLR and m.supportRows.len > 0 and m.nRecords > 0
  for r in 0 ..< m.dim:
    for c in 0 ..< m.rows[r].len:
      let raw = m.rows[r][c]
      let score = if isLR:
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
        freq:       if isLR: NaN else: float(raw) / norm,
        prevalence: if hasSupport: prev else: NaN,
        score:      score,
        wordInt:    word,
        matIdx:     matIdx,
      )

proc words(
    files:     seq[string],
    top:       int    = 0,
    minScore:  float  = NegInf,
    minPrev:   float  = 0.0,
    logRatio:  bool   = false,
    expandRc:  bool   = false,
    noHeader:  bool   = false,
    positions: seq[string] = @[],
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
  ## --min-score defaults to -inf so negative (src-b enriched) words are
  ## included by default; raw count matrices are unaffected (counts ≥ 0).
  ##
  ## Files can be individual .imago paths or directories; directories are
  ## expanded to all *.imago files within them.
  ##
  ## --positions rescans the given FASTA/FASTQ file(s) and emits a BED6
  ## file (stdout) with one line per occurrence of each selected word.
  ## BED columns: chrom, start (0-based), end, word, score, strand.
  ## Strand is '.' for single-strand matrices; '+'/'-' for double-strand,
  ## where '+' means the word matched in its canonical orientation.
  ## Combine with --top to report only the highest-scoring words.
  ##
  ## Examples:
  ##   imago words matrices/
  ##   imago words matrices/ --top 20 --min-score 0.001
  ##   imago words logratio/ --log-ratio --top 50 --min-score 1.0
  ##   imago words mat.imago --expand-rc --min-prev 0.1
  ##   imago words matrices/ --top 50 --positions genome.fa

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

  # Load matrices, tracking index for positions scan.
  var matrices: seq[Matrix]
  var rows: seq[WordRow]
  for path in paths:
    let m = loadMatrix(path)
    rows.add collectWords(m, logRatio, minScore, minPrev, expandRc, matrices.len)
    matrices.add(m)

  rows.sort(proc(a, b: WordRow): int =
    cmp(b.score, a.score))   # descending

  if top > 0 and rows.len > top: rows.setLen(top)

  if positions.len > 0:
    # ── BED output: rescan sequences, emit one line per occurrence ──
    # Build per-matrix set of selected canonical word integers.
    var wordSets = newSeq[HashSet[int]](matrices.len)
    for i in 0 ..< matrices.len: wordSets[i] = initHashSet[int]()
    # Build score lookup: (matIdx, wordInt) → score
    var scoreLookup = initTable[(int, int), float64]()
    for row in rows:
      wordSets[row.matIdx].incl(row.wordInt)
      scoreLookup[(row.matIdx, row.wordInt)] = row.score

    if not noHeader:
      echo "# chrom\tstart\tend\tword\tscore\tstrand"
    for sf in positions:
      for rec in readFQ(sf):
        let seqName = rec.name.splitWhitespace()[0]
        let s = rec.sequence
        for mi, m in matrices:
          if wordSets[mi].len == 0: continue
          let plen = m.pat.patLen
          if s.len < plen: continue
          for start in 0 .. s.len - plen:
            let rawWord = encodeWord(s, start, m.pat.positions)
            if rawWord < 0: continue
            let (r, c) = m.getCell(rawWord)
            let canonical = cellToWord(m, r, c)
            if canonical notin wordSets[mi]: continue
            let sc = scoreLookup.getOrDefault((mi, canonical), 0.0)
            let strandChar =
              if m.strand == Single: '.'
              elif rawWord == canonical: '+'
              else: '-'
            echo &"{seqName}\t{start}\t{start + plen}\t" &
                 &"{decodeWordInt(m.pat, canonical)}\t{sc:.6g}\t{strandChar}"
  else:
    # ── Default TSV output ──
    # isLR: any loaded matrix has the flag set, or --log-ratio was passed manually
    let isLR    = logRatio or matrices.anyIt(it.isLogRatio)
    let hasRc   = expandRc
    let hasPrev = rows.anyIt(not isNaN(it.prevalence))
    if not noHeader:
      var hdr = "pattern\tword"
      if hasRc: hdr &= "\trc_word"
      if isLR:  hdr &= "\tlog_ratio"
      else:     hdr &= "\tcount\tfreq"
      if hasPrev: hdr &= "\tprevalence"
      echo hdr
    for row in rows:
      var line = &"{row.pattern}\t{row.word}"
      if hasRc: line &= &"\t{row.rcWord}"
      if isLR:  line &= &"\t{row.score:.6g}"
      else:     line &= &"\t{row.count}\t{row.freq:.8g}"
      if hasPrev:
        if isNaN(row.prevalence): line &= "\t."
        else:                     line &= &"\t{row.prevalence:.6g}"
      echo line

# ══════════════════════════════════════════════════════════════════════
# Enrichment statistics helpers
# ══════════════════════════════════════════════════════════════════════

func lnchoose(n, k: int64): float =
  ## Log binomial coefficient via lgamma.
  if k < 0 or k > n: return NegInf
  if k == 0 or k == n: return 0.0
  lgamma(float(n) + 1.0) - lgamma(float(k) + 1.0) - lgamma(float(n - k) + 1.0)

func fisherOneGreater(a, b, c, d: int64): float =
  ## One-sided Fisher's exact p-value P(X >= a | row/column totals fixed).
  ## 2×2 layout:  fg_yes=a  fg_no=b  /  bg_yes=c  bg_no=d.
  let N = a + b + c + d
  let K = a + c          # column-1 total (word-positive observations)
  let n = a + b          # row-1 total    (foreground total)
  if N <= 0 or n <= 0 or K <= 0: return 1.0
  let lo = max(0'i64, n + K - N)
  let hi = min(n, K)
  if a < lo or a > hi: return 1.0
  # For large marginals the loop would be too large; fall back to normal approx.
  if n > 100_000 or K > 100_000:
    let pPool = float(K) / float(N)
    let n1    = float(n)
    let n2    = float(N - n)
    if pPool <= 0.0 or pPool >= 1.0 or n2 <= 0.0: return 1.0
    let z = (float(a) / n1 - float(c) / n2) /
            sqrt(pPool * (1.0 - pPool) * (1.0 / n1 + 1.0 / n2))
    return 0.5 * erfc(z / sqrt(2.0))
  # Exact hypergeometric tail P(X >= a).
  # Loop runs at most min(n,K)+1 times; fast for small gene sets.
  let nIter = int(hi - lo) + 1
  var logPs = newSeq[float](nIter)
  for i in 0 ..< nIter:
    let k = lo + int64(i)
    logPs[i] = lnchoose(K, k) + lnchoose(N - K, n - k) - lnchoose(N, n)
  # Normalise relative to max log-probability for numerical stability.
  let maxLP = logPs.max
  var total = 0.0
  var tail  = 0.0
  for i, lp in logPs:
    let p = exp(lp - maxLP)
    total += p
    if lo + int64(i) >= a: tail += p
  if total > 0.0: tail / total else: 1.0

func twoProportionZGreater(a, b, c, d: int64): float =
  ## One-sided z-test p-value P(fg proportion > bg proportion).
  let n1 = float(a + b)
  let n2 = float(c + d)
  if n1 <= 0.0 or n2 <= 0.0: return 1.0
  let pPool = float(a + c) / float(a + b + c + d)
  if pPool <= 0.0 or pPool >= 1.0: return 1.0
  let z = (float(a) / n1 - float(c) / n2) /
          sqrt(pPool * (1.0 - pPool) * (1.0 / n1 + 1.0 / n2))
  0.5 * erfc(z / sqrt(2.0))

proc bhFDR(pvals: seq[float]): seq[float] =
  ## Benjamini-Hochberg adjusted p-values (step-up), clamped to [0, 1].
  let m = pvals.len
  result = newSeq[float](m)
  if m == 0: return
  var order = toSeq(0 ..< m)
  order.sort(proc(a, b: int): int = cmp(pvals[a], pvals[b]))
  var minSoFar = 1.0
  for rank in countdown(m - 1, 0):
    let i = order[rank]
    let adj = pvals[i] * float(m) / float(rank + 1)
    minSoFar = min(adj, minSoFar)
    result[i] = min(minSoFar, 1.0)

# ══════════════════════════════════════════════════════════════════════
# Subcommand: enrich
# ══════════════════════════════════════════════════════════════════════

type EnrichRow = object
  pattern:    string
  word:       string
  fgCount:    int64
  fgTotal:    int64
  bgCount:    int64
  bgTotal:    int64
  log2Enrich: float
  pval:       float
  padj:       float

proc buildEnrichMatrices(inputs: seq[string]; pats: seq[Pattern];
                         sm: StrandMode; cm: CountMode): seq[Matrix] =
  ## Build matrices sequentially from FASTA/FASTQ (no intermediate disk I/O).
  result = newSeq[Matrix](pats.len)
  for i, pat in pats: result[i] = newMatrix(pat, sm, cm)
  for inp in inputs:
    for rec in readFQ(inp):
      for m in result: m.countSeq(rec.sequence)
  for m in result: m.inputPaths = inputs

proc enrich(
    fg:       seq[string],
    bg:       seq[string] = @[],
    matFg:    string = "",
    matBg:    string = "",
    def:      int    = 8,
    undef:    int    = 4,
    maxUndef: int    = -1,
    maxPat:   int    = 0,
    locked:   bool   = true,
    strand:   string = "single",
    patFile:  string = "",
    top:      int    = 0,
    minLog2:  float  = NegInf,
    maxPadj:  float  = 1.0,
    noHeader: bool   = false,
    presence: bool   = true,
) =
  ## Test spaced-word enrichment: foreground vs background corpus.
  ##
  ## Counts each canonical spaced word in foreground and background, then
  ## applies a one-sided test (word more frequent in foreground?) and
  ## Benjamini-Hochberg FDR correction across all words and patterns jointly.
  ##
  ## By default (--presence) uses presence/absence per input sequence, giving
  ## a 2×2 contingency table suitable for Fisher's exact test.  Requires
  ## matrices with --count-mode presence or both (the default for in-memory
  ## builds here).  Pass --no-presence to use raw occurrence counts with a
  ## two-proportion z-test instead (appropriate for genome vs genome comparisons).
  ##
  ## Note: overlapping spaced words within a sequence are not independent.
  ## Presence mode reduces but does not eliminate this dependence.  Treat
  ## p-values as a ranking heuristic; use padj to control FDR.
  ##
  ## Input modes (use one):
  ##   FASTA build: imago enrich proms.fa --bg genome.fa
  ##   Pre-built:   imago enrich --mat-fg fg/ --mat-bg bg/
  ##
  ## Examples:
  ##   imago enrich cra_bound.fa --bg upstream.fa --top 50
  ##   imago enrich --mat-fg fg/ --mat-bg bg/ --max-padj 0.05
  ##   imago enrich cra.fa --bg genome.fa --def 6 --max-undef 6
  ##   imago enrich chip.fa --bg input.fa --no-presence --top 100

  let useFasta  = fg.len > 0 or bg.len > 0
  let useMatDir = matFg.len > 0 or matBg.len > 0
  if useFasta and useMatDir:
    die("Cannot mix positional fg/bg files with --mat-fg/--mat-bg directories.")
  if useFasta and fg.len == 0: die("Foreground FASTA file(s) required (positional args).")
  if useFasta and bg.len == 0: die("--bg FASTA file(s) required.")
  if useMatDir and matFg.len == 0: die("--mat-fg directory required.")
  if useMatDir and matBg.len == 0: die("--mat-bg directory required.")
  if not useFasta and not useMatDir:
    die("Provide foreground FASTA (positional) + --bg, or --mat-fg + --mat-bg.")

  let sm = resolveStrand(strand)
  var fgMats, bgMats: seq[Matrix]

  if useFasta:
    let pats = resolvePats(def, undef, maxUndef, maxPat, locked, patFile)
    let cm   = if presence: cmBoth else: cmOccurrences
    tick("Building foreground matrices…")
    fgMats = buildEnrichMatrices(fg, pats, sm, cm)
    clearTick()
    tick("Building background matrices…")
    bgMats = buildEnrichMatrices(bg, pats, sm, cm)
    clearTick()
    logInfo(&"{pats.len} pattern(s)  strand={strand}  def={def}" &
            &"  fg={fgMats[0].nRecords} seqs  bg={bgMats[0].nRecords} seqs")
  else:
    var fgPaths: seq[string]
    for f in walkFiles(matFg / "*.imago"): fgPaths.add(f)
    if fgPaths.len == 0: die("No .imago matrices in " & matFg)
    for p in fgPaths: fgMats.add(loadMatrix(p))
    for mfg in fgMats:
      let bpath = matBg / mfg.pat.patString & ".imago"
      if not fileExists(bpath):
        die("Background matrix not found for pattern " & mfg.pat.patString &
            " in " & matBg)
      bgMats.add(loadMatrix(bpath))
    logInfo(&"{fgMats.len} pattern pair(s) loaded  fg={fgMats[0].nRecords} seqs  bg={bgMats[0].nRecords} seqs")

  # Decide which counts to use for the test.  Presence capability must be
  # uniform across all pattern pairs: pooling Fisher and z-test p-values in a
  # single BH correction would make padj incomparable, so mixed modes are
  # rejected rather than silently switching tests per pair.
  var nWithSup = 0
  for m in fgMats:
    if m.supportRows.len > 0: nWithSup.inc
  for m in bgMats:
    if m.supportRows.len > 0: nWithSup.inc
  let nMats = fgMats.len + bgMats.len
  if presence and nWithSup > 0 and nWithSup < nMats:
    die("Mixed presence data across matrix pairs (some built with --count-mode presence/both, others occurrences). Rebuild all matrices with a consistent --count-mode.")
  let usePresence = presence and nWithSup > 0
  if presence and nWithSup == 0:
    logWarn("Matrices have no presence data; rebuild with --count-mode presence or both.")
    logWarn("Falling back to occurrence counts + two-proportion z-test.")

  # Collect enrichment rows from all patterns.
  var rows: seq[EnrichRow]
  for pi in 0 ..< fgMats.len:
    let mfg   = fgMats[pi]
    let mbg   = bgMats[pi]
    let fgTot = int64(if usePresence: mfg.nRecords else: mfg.validWindows)
    let bgTot = int64(if usePresence: mbg.nRecords else: mbg.validWindows)
    if fgTot <= 0 or bgTot <= 0: continue

    for r in 0 ..< mfg.dim:
      for c in 0 ..< mfg.rows[r].len:
        let fgCnt = int64(
          if usePresence:
            if r < mfg.supportRows.len and c < mfg.supportRows[r].len:
              mfg.supportRows[r][c] else: 0'u32
          else: mfg.rows[r][c])
        if fgCnt == 0: continue   # skip words absent from the foreground

        let bgCnt = int64(
          if usePresence:
            if r < mbg.supportRows.len and c < mbg.supportRows[r].len:
              mbg.supportRows[r][c] else: 0'u32
          else:
            if c < mbg.rows[r].len: mbg.rows[r][c] else: 0'u32)

        let fgFreq = float(fgCnt) / float(fgTot)
        let bgFreq = float(bgCnt) / float(bgTot)
        let log2e  = if bgFreq > 0.0: log2(fgFreq / bgFreq) else: Inf

        let a  = fgCnt
        let b  = fgTot - fgCnt
        let c2 = bgCnt
        let d  = bgTot - bgCnt
        let pval = if usePresence: fisherOneGreater(a, b, c2, d)
                   else:           twoProportionZGreater(a, b, c2, d)

        rows.add EnrichRow(
          pattern:    mfg.pat.patString,
          word:       decodeWordInt(mfg.pat, cellToWord(mfg, r, c)),
          fgCount:    fgCnt,
          fgTotal:    fgTot,
          bgCount:    bgCnt,
          bgTotal:    bgTot,
          log2Enrich: log2e,
          pval:       pval,
        )

  if rows.len == 0:
    logWarn("No words found in foreground; nothing to report.")
    return

  # Benjamini-Hochberg across all words from all patterns jointly.
  let padjs = bhFDR(rows.mapIt(it.pval))
  for i in 0 ..< rows.len: rows[i].padj = padjs[i]

  # Sort: padj ascending, pval ascending, log2 enrichment descending.
  rows.sort(proc(a, b: EnrichRow): int =
    if a.padj != b.padj: cmp(a.padj, b.padj)
    elif a.pval != b.pval: cmp(a.pval, b.pval)
    else: cmp(b.log2Enrich, a.log2Enrich))

  # Apply --min-log2 and --max-padj filters, then cap with --top.
  rows = rows.filterIt(it.log2Enrich >= minLog2 and it.padj <= maxPadj)
  if top > 0 and rows.len > top: rows.setLen(top)

  # Emit TSV.
  let testLabel = if usePresence: "fisher_exact" else: "z_test"
  if not noHeader:
    let m0 = fgMats[0]
    echo "# test=" & testLabel &
         (if usePresence: "  fg_seqs=" & $m0.nRecords & "  bg_seqs=" & $bgMats[0].nRecords
          else: "  fg_windows=" & $m0.validWindows & "  bg_windows=" & $bgMats[0].validWindows)
    echo "pattern\tword\tfg_count\tfg_total\tbg_count\tbg_total\tlog2_enrichment\tpval\tpadj"
  for row in rows:
    let log2s =
      if row.log2Enrich == Inf:     "Inf"
      elif row.log2Enrich == NegInf: "-Inf"
      elif isNaN(row.log2Enrich):   "NaN"
      else:                         &"{row.log2Enrich:.4f}"
    echo &"{row.pattern}\t{row.word}\t{row.fgCount}\t{row.fgTotal}\t" &
         &"{row.bgCount}\t{row.bgTotal}\t{log2s}\t{row.pval:.4e}\t{row.padj:.4e}"
  logInfo(&"{rows.len} words emitted  test={testLabel}")

# ══════════════════════════════════════════════════════════════════════
# Subcommand: match  (rank spaced words against an IUPAC motif)
# ══════════════════════════════════════════════════════════════════════

func iupacMask(c: char): int =
  ## Return a 4-bit bitmask (A=1, C=2, G=4, T=8) for an IUPAC base code.
  ## Returns 0 for unrecognised characters (treated as wildcard below).
  case c.toUpperAscii
  of 'A': 0b0001
  of 'C': 0b0010
  of 'G': 0b0100
  of 'T', 'U': 0b1000
  of 'R': 0b0101  # A|G
  of 'Y': 0b1010  # C|T
  of 'S': 0b0110  # C|G
  of 'W': 0b1001  # A|T
  of 'K': 0b1100  # G|T
  of 'M': 0b0011  # A|C
  of 'B': 0b1110  # C|G|T
  of 'D': 0b1101  # A|G|T
  of 'H': 0b1011  # A|C|T
  of 'V': 0b0111  # A|C|G
  of 'N', '-', '.', '?': 0b1111
  else: 0b1111    # treat unknown as wildcard

func rcIupacMask(mask: int): int =
  ## Reverse-complement of an IUPAC bitmask (swap A↔T, C↔G).
  let a = (mask shr 0) and 1
  let c = (mask shr 1) and 1
  let g = (mask shr 2) and 1
  let t = (mask shr 3) and 1
  (t shl 0) or (g shl 1) or (c shl 2) or (a shl 3)  # T→A C→G G→C A→T

func baseBit(b: int): int =
  ## Convert a 2-bit base encoding (A=0,C=1,G=2,T=3) to its IUPAC bitmask bit.
  1 shl b

func wordCompatibility(pat: Pattern; wordInt: int; motifMasks: seq[int]): float =
  ## Fraction of defined positions where the word's base is allowed by the IUPAC mask.
  ## motifMasks is indexed by position in the motif string (same length as pat.positions).
  if motifMasks.len == 0 or pat.def == 0: return 0.0
  let n = min(pat.def, motifMasks.len)
  var matches = 0
  var w = wordInt
  # Bases are stored MSB-first in pat.positions order; decode from LSB.
  for i in countdown(n - 1, 0):
    let b = w and 3
    if (baseBit(b) and motifMasks[i]) != 0: inc matches
    w = w shr 2
  float(matches) / float(n)

proc parseMotifMasks(motif: string; pat: Pattern): seq[int] =
  ## Extract IUPAC masks for each defined position of pat from the motif string.
  ## Gaps ('-') in the motif are skipped — only defined positions are matched.
  ## If the motif is shorter than pat.def defined positions, remaining positions
  ## are treated as N (wildcard).
  var defined: seq[char]
  for c in motif:
    if c != '-': defined.add(c)
  result = newSeq[int](pat.def)
  for i in 0 ..< pat.def:
    result[i] = if i < defined.len: iupacMask(defined[i]) else: 0b1111

proc rcMotifMasks(masks: seq[int]): seq[int] =
  ## Reverse-complement of a mask sequence.
  result = newSeq[int](masks.len)
  for i, m in masks:
    result[masks.len - 1 - i] = rcIupacMask(m)

proc matchMotif(
    files:      seq[string],
    motif:      string = "",
    top:        int    = 0,
    minCompat:  float  = 0.0,
    minScore:   float  = NegInf,
    minPrev:    float  = 0.0,
    logRatio:   bool   = false,
    bothOrient: bool   = true,
    noHeader:   bool   = false,
) =
  ## Rank spaced words in matrix files by compatibility with an IUPAC motif.
  ##
  ## For each canonical spaced word, computes the fraction of defined positions
  ## where the word's base is permitted by the corresponding IUPAC code in the
  ## motif (compatibility = 0–1).  Gaps in the motif are skipped; only the
  ## defined (non-gap) characters are matched against the word's defined bases
  ## in order.  A motif shorter than the word's weight treats trailing positions
  ## as N (wildcard).
  ##
  ## --both-orient (default on) also scores the reverse complement of each word
  ## against the RC of the motif and reports the best of the two orientations.
  ##
  ## Output TSV columns: pattern, word, compatibility, score, [prevalence].
  ## Rows are sorted by compatibility descending, then score descending.
  ##
  ## Examples:
  ##   imago match matrices/ --motif CGGNNNNNNNNNNNCCG
  ##   imago match matrices/ --motif TGASTCAG --top 50 --min-compat 0.8
  ##   imago match logratio/ --log-ratio --motif ACGT
  ##   imago match mat.imago --motif NNACGTNN --no-both-orient

  if files.len == 0: die("Pass .imago paths or directories as arguments.")
  if motif.len == 0: die("--motif IUPAC string required.")

  # Expand directories.
  var paths: seq[string]
  for f in files:
    if dirExists(f):
      for p in walkFiles(f / "*.imago"): paths.add(p)
    elif fileExists(f):
      paths.add(f)
    else:
      logWarn(&"not found: {f}")
  if paths.len == 0: die("No .imago files found.")

  type MatchRow = object
    pattern:    string
    word:       string
    compat:     float
    score:      float
    prevalence: float

  var rows: seq[MatchRow]

  for path in paths:
    let m = loadMatrix(path)
    let isLR       = m.isLogRatio or logRatio
    let norm       = if m.validWindows > 0: float(m.validWindows) else: 1.0
    let hasSupport = not isLR and m.supportRows.len > 0 and m.nRecords > 0

    # Build IUPAC masks for this pattern's defined positions.
    let fwdMasks = parseMotifMasks(motif, m.pat)
    let rcMasks  = rcMotifMasks(fwdMasks)

    for r in 0 ..< m.dim:
      for c in 0 ..< m.rows[r].len:
        let raw = m.rows[r][c]

        # Apply minScore filter.
        let score = if isLR: float(cast[float32](raw)) else: float(raw) / norm
        if score < minScore: continue

        # Prevalence filter.
        let prev = if hasSupport:
                     float(m.supportRows[r][c]) / float(m.nRecords)
                   else: NaN
        if minPrev > 0.0 and hasSupport and prev < minPrev: continue

        let wordInt = cellToWord(m, r, c)
        let fwdCompat = wordCompatibility(m.pat, wordInt, fwdMasks)
        let compat =
          if bothOrient:
            let rcInt = rcOfWord(m, wordInt)
            max(fwdCompat, wordCompatibility(m.pat, rcInt, rcMasks))
          else: fwdCompat

        if compat < minCompat: continue

        rows.add MatchRow(
          pattern:    m.pat.patString,
          word:       decodeWordInt(m.pat, wordInt),
          compat:     compat,
          score:      score,
          prevalence: prev,
        )

  rows.sort(proc(a, b: MatchRow): int =
    if a.compat != b.compat: cmp(b.compat, a.compat)
    else: cmp(b.score, a.score))

  if top > 0 and rows.len > top: rows.setLen(top)

  let hasPrev = rows.anyIt(not isNaN(it.prevalence))
  if not noHeader:
    var hdr = "pattern\tword\tcompatibility\tscore"
    if hasPrev: hdr &= "\tprevalence"
    echo hdr
  for row in rows:
    var line = &"{row.pattern}\t{row.word}\t{row.compat:.4f}\t{row.score:.6g}"
    if hasPrev:
      if isNaN(row.prevalence): line &= "\t."
      else:                     line &= &"\t{row.prevalence:.6g}"
    echo line
  logInfo(&"{rows.len} words emitted  motif={motif}")

# ══════════════════════════════════════════════════════════════════════
# Subcommand: sweep (parameter sweep of (def,undef) with joint BH FDR)
# ══════════════════════════════════════════════════════════════════════

type SweepRow = object
  def:        int
  undef:      int
  pattern:    string
  word:       string
  fgCount:    int64
  fgTotal:    int64
  bgCount:    int64
  bgTotal:    int64
  log2Enrich: float
  pval:       float
  padj:       float

proc sweep(
    fg:       seq[string],
    bg:       seq[string] = @[],
    defs:     seq[int]    = @[6, 8],
    maxUndef: int         = -1,
    locked:   bool        = true,
    strand:   string      = "single",
    top:      int         = 0,
    minLog2:  float       = NegInf,
    maxPadj:  float       = 1.0,
    noHeader: bool        = false,
    presence: bool        = true,
    dedup:    bool        = false,
) =
  ## Parameter sweep over (def, undef) combinations with joint BH FDR.
  ##
  ## For each pair (d, u) where d is in --defs and u ranges from 2 to
  ## --max-undef (default = d) in steps of 2, builds foreground and
  ## background matrices in-memory and collects enrichment rows.  All
  ## rows from all parameter combinations are pooled and a single joint
  ## Benjamini-Hochberg correction is applied, so adjusted p-values are
  ## comparable across the sweep.
  ##
  ## Use --dedup to keep at most one row per (def, word) pair — the row
  ## with the lowest adjusted p-value — removing redundancy when the same
  ## defined-base word is detected by multiple patterns with different gap
  ## arrangements.
  ##
  ## Examples:
  ##   imago sweep bound.fa --bg upstream.fa
  ##   imago sweep bound.fa --bg upstream.fa --defs 6 8 --max-undef 8
  ##   imago sweep bound.fa --bg upstream.fa --max-padj 0.05 --dedup
  ##   imago sweep chip.fa  --bg input.fa --strand double --top 100

  if fg.len == 0: die("Foreground FASTA file(s) required (positional args).")
  if bg.len == 0: die("--bg FASTA file(s) required.")

  let sm = resolveStrand(strand)
  let cm = if presence: cmBoth else: cmOccurrences

  var allRows: seq[SweepRow]

  for d in defs:
    if d mod 2 != 0: die(&"--defs values must be even; got {d}")
    let uMax = if maxUndef < 0: d else: maxUndef
    var u = 2
    while u <= uMax:
      let pats = toSeq(genPatterns(d, u, locked, 0))
      if pats.len == 0:
        u += 2
        continue

      tick(&"Building matrices  def={d}  undef={u}  patterns={pats.len}…")
      let fgMats = buildEnrichMatrices(fg, pats, sm, cm)
      let bgMats = buildEnrichMatrices(bg, pats, sm, cm)
      clearTick()

      let hasFgPres = fgMats.len > 0 and fgMats[0].supportRows.len > 0
      let hasBgPres = bgMats.len > 0 and bgMats[0].supportRows.len > 0
      let usePres   = presence and hasFgPres and hasBgPres

      let rowsBefore = allRows.len
      for pi in 0 ..< fgMats.len:
        let mfg   = fgMats[pi]
        let mbg   = bgMats[pi]
        let fgTot = int64(if usePres: mfg.nRecords else: mfg.validWindows)
        let bgTot = int64(if usePres: mbg.nRecords else: mbg.validWindows)
        if fgTot <= 0 or bgTot <= 0: continue

        for r in 0 ..< mfg.dim:
          for c2 in 0 ..< mfg.rows[r].len:
            let fgCnt = int64(
              if usePres: mfg.supportRows[r][c2]
              else:        mfg.rows[r][c2])
            if fgCnt == 0: continue

            let bgCnt = int64(
              if usePres:
                if r < mbg.supportRows.len and c2 < mbg.supportRows[r].len:
                  mbg.supportRows[r][c2] else: 0'u32
              else:
                if c2 < mbg.rows[r].len: mbg.rows[r][c2] else: 0'u32)

            let fgFreq = float(fgCnt) / float(fgTot)
            let bgFreq = float(bgCnt) / float(bgTot)
            let log2e  = if bgFreq > 0.0: log2(fgFreq / bgFreq) else: Inf
            let a   = fgCnt;       let b  = fgTot - fgCnt
            let cct = bgCnt;       let dd = bgTot - bgCnt
            let pval = if usePres: fisherOneGreater(a, b, cct, dd)
                       else:        twoProportionZGreater(a, b, cct, dd)
            allRows.add SweepRow(
              def:        d,
              undef:      u,
              pattern:    mfg.pat.patString,
              word:       decodeWordInt(mfg.pat, cellToWord(mfg, r, c2)),
              fgCount:    fgCnt,
              fgTotal:    fgTot,
              bgCount:    bgCnt,
              bgTotal:    bgTot,
              log2Enrich: log2e,
              pval:       pval,
            )

      logInfo(&"def={d}  undef={u}  raw_words={allRows.len - rowsBefore}")
      u += 2

  if allRows.len == 0:
    logWarn("No words found in foreground; nothing to report.")
    return

  # Joint BH FDR across all (def, undef) combinations.
  let padjs = bhFDR(allRows.mapIt(it.pval))
  for i in 0 ..< allRows.len: allRows[i].padj = padjs[i]

  # Sort: padj ascending, pval ascending, log2 enrichment descending.
  allRows.sort(proc(a, b: SweepRow): int =
    if a.padj != b.padj: cmp(a.padj, b.padj)
    elif a.pval != b.pval: cmp(a.pval, b.pval)
    else: cmp(b.log2Enrich, a.log2Enrich))

  # Apply --min-log2 and --max-padj filters.
  allRows = allRows.filterIt(it.log2Enrich >= minLog2 and it.padj <= maxPadj)

  # --dedup: keep best row per (def, word), discarding redundant gap arrangements.
  if dedup:
    var seen: Table[string, bool]
    var deduped: seq[SweepRow]
    for row in allRows:
      let key = $row.def & "\t" & row.word.replace("-", "")
      if key notin seen:
        seen[key] = true
        deduped.add row
    allRows = deduped

  if top > 0 and allRows.len > top: allRows.setLen(top)

  if not noHeader:
    echo "def\tundef\tpattern\tword\tfg_count\tfg_total\tbg_count\tbg_total\tlog2_enrichment\tpval\tpadj"
  for row in allRows:
    let log2s =
      if row.log2Enrich == Inf:      "Inf"
      elif row.log2Enrich == NegInf: "-Inf"
      elif isNaN(row.log2Enrich):    "NaN"
      else:                          &"{row.log2Enrich:.4f}"
    echo &"{row.def}\t{row.undef}\t{row.pattern}\t{row.word}\t" &
         &"{row.fgCount}\t{row.fgTotal}\t{row.bgCount}\t{row.bgTotal}\t" &
         &"{log2s}\t{row.pval:.4e}\t{row.padj:.4e}"
  logInfo(&"{allRows.len} words emitted  sweep={defs.len} def(s)")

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
    [enrich,   doc = "Test spaced-word enrichment: fg vs bg corpus (Fisher/z-test + BH FDR)"],
    [sweep,    doc = "Sweep (def,undef) parameter space; joint BH FDR across all combinations"],
    [matchMotif, cmdName = "match",
                 doc = "Rank spaced words by compatibility with an IUPAC motif"],
    [hist,     doc = "Histogram of image-vector values"],
    [poisson,  doc = "Theoretical Poisson word-count distribution"],
  )
