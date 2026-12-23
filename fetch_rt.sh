#!/bin/bash
# Downloads the source package of M. Reiterer and E. Trubowitz, "Choptuik's critical spacetime exists"
# (arXiv:1203.3766v1), checks its SHA-256 and unpacks it where the scripts expect it. This repository does not
# redistribute any file of that package: arXiv holds it under a licence that does not allow others to do so.
set -euo pipefail
cd "$(dirname "$0")"
SHA=3001c85ab701b60262aa1de7e2f2511e6780d3d7f27cdbcfa9429994423e4295
mkdir -p ext rt_n ref/dados
T=ext/rt-1203.3766v1.tar.gz
[ -f "$T" ] || curl -sSfL -o "$T" https://arxiv.org/src/1203.3766v1
echo "$SHA  $T" | sha256sum -c -
rm -rf ext/rt-src && mkdir ext/rt-src && tar xzf "$T" -C ext/rt-src
S=ext/rt-src/anc/sourcecode
rm -rf rt_n/orig && mkdir rt_n/orig && cp "$S"/*.c "$S"/*.h "$S"/Makefile "$S"/RefA.dat rt_n/orig/
cp "$S/RefA.dat" ref/dados/RefA.dat
echo "RT package ready: rt_n/orig (C code, n = 2), ext/rt-src/choptuik.tex"
