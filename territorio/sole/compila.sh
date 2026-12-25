#!/bin/sh
# Compila sole.c in WebAssembly (con e senza SIMD) e mette il risultato nella riga "const SOLW" di web/index.html. Servono clang e lld.
set -e
cd "$(dirname "$0")"; T=$(mktemp -d)
for m in simd base; do
  F=; [ $m = simd ] && F=-msimd128
  clang --target=wasm32 -nostdlib -O3 $F -ffast-math -fno-math-errno -Wl,--no-entry -Wl,--import-memory -Wl,-z,stack-size=8192 -Wl,--strip-all -o "$T/$m.wasm" sole.c
done
python3 - "$T" <<'P'
import base64, re, sys
b = [base64.b64encode(open(f'{sys.argv[1]}/{m}.wasm', 'rb').read()).decode() for m in ('simd', 'base')]
p = '../../web/index.html'; s = open(p, encoding='utf-8', newline='').read()
s, n = re.subn(r"const SOLW = \[[^\]]*\];", f"const SOLW = ['{b[0]}', '{b[1]}'];", s); assert n == 1, n
open(p, 'w', encoding='utf-8', newline='').write(s)
P
rm -r "$T"
