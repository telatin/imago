---
layout: default
title: imago list
command: list
description: Preview the spaced-word patterns for a set of parameters.
permalink: /usage/list/
---

# `imago list`

Enumerate reverse-symmetric spaced-word patterns without building anything.

```bash
imago list [options]
```

| Option | Short | Default | Description |
|---|---|---|---|
| `--def` | `-d` | `8` | Defined positions (even) |
| `--undef` | `-u` | `4` | Gap positions (zero or more) |
| `--maxUndef` | | `-1` | When non-negative, use all gap counts from 0 through this value instead of `--undef` |
| `--maxPat` | `-m` | `0` | Limit output (0 = all) |
| `--locked` | `-l` | `true` | Only full-length patterns |
| `--patFile` | `-p` | — | Load patterns from file instead |
| `--lengths` | | `false` | Also print pattern length column |

```bash
# Standard 10-pattern ensemble
imago list --def 6 --undef 6

# Show lengths too
imago list --def 8 --undef 4 --lengths

# Load a custom pattern file (tab-separated: id TAB pattern)
imago list --patFile my_patterns.txt
```
