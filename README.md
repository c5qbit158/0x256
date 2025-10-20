# 0x256
Finds the nearest XTerm 256-color match for a user-provided hexadecimal RGB (RRGGBB) value using the CIEDE2000 color difference formula.

## Installation
Clone the repository:
<pre>git clone https://github.com/c5qbit158/0x256.git</pre>

Compile (requires gcc):
<pre>gcc -std=c99 -O3 -march=native -mtune=native -ffast-math -funroll-loops -fomit-frame-pointer -flto -fno-math-errno -fstrict-aliasing 0x256.c -lm -o 0x256</pre>

Run:
<pre>./0x256</pre>
