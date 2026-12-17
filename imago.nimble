# Package
version       = "0.2.0"
author        = "Andrea Telatin, Quadram Institute Bioscience"
description   = "Spaced-word image vectors for DNA sequences"
license       = "MIT"
bin           = @["imago"]

# Dependencies
requires "nim    >= 2.0.0"
requires "cligen    >= 1.12.0"
requires "readfx    >= 0.0.4"
requires "malebolgia >= 1.3.0"

task test, "Run the test suite":
  exec "nim c -r -d:imagoTest --path:. tests/test_imago.nim"
