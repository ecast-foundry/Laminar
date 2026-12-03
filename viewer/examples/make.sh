#!/bin/sh
# Regenerate the bundled examples. Run from the root of Laminar after
# `cargo build`:  sh viewer/examples/make.sh
set -e
L="${LAMINAR:-target/debug/laminar} --no-config"
E=viewer/examples
C=$E/cells
x() { out=$1; shift; $L "$@" -e sandwich > "$E/$out.sandwich"; echo "$out"; }

x MoS2_1H_chiral_bilayer    chain "+0*j(+k-k)/*j(+k-k)+0" -o OneH --reference-cell examples/MoS2_1H.toml
x MoS2_3R_trilayer          chain "+0*Mo(+S-S)/(+S-S)+0*Mo/*Mo(+S-S)+0" -o OneH --atoms Mo,S --reference-cell examples/MoS2_1H.toml
x MoS2_2H_trilayer          chain "+0*Mo(+S-S)/*Mo+0(+S-S)/+0*Mo(+S-S)" -o OneH --atoms Mo,S --reference-cell examples/MoS2_1H.toml
x MoSSe_Janus_bilayer       chain "+0*j(+k-l)/+0*j(+l-k)" -o Janus1H --reference-cell examples/MoSSe_Janus1H.toml
x MoSSe_Janus1T_bilayer     chain "+k-l*j/+k*j-l" -o Janus1T --reference-cell examples/MoSSe_Janus1H.toml
x graphene_AB_bilayer       chain "+0+C+C/+C+0+C" -o PL --atoms C --reference-cell $C/graphene.toml
x graphene_ABC_trilayer     chain "+0+C+C/+C+0+C/+C+C+0" -o PL --atoms C --reference-cell $C/graphene.toml
x hBN_AAprime_bilayer       chain "+0+B+N/+0+N+B" -o BPL --atoms B,N --reference-cell $C/hBN.toml
x hBN_chiral_bilayer        chain "+0+B+N/+B+N+0" -o BPL --atoms B,N --reference-cell $C/hBN.toml
x silicene_chiral_bilayer   chain "+0+Si-Si/+Si+0-Si" -o BU --atoms Si --reference-cell $C/silicene.toml
x TiS2_1T_chiral_bilayer    chain "+S-S*Ti/+S*Ti-S" -o OneT --atoms Ti,S --reference-cell $C/TiS2_1T.toml
x Cu_fcc_ABC                chain ABC -o cp --reference-cell $C/Cu_close_packed.toml
x Cu_hcp_ABAB               chain ABAB -o cp --reference-cell $C/Cu_close_packed.toml
x square_diagB_bilayer      chain "+0+X+0-X/+X+0-X+0" -o sq:diagB --atoms X --reference-cell $C/square_Se.toml
x rect_longB_bilayer        chain "+0+0+P-P/+P-P+0+0" -o rect:longB --atoms P --reference-cell $C/rect_P.toml
x FeSe_shifted_bilayer      chain "+Se*Fe-Se*Fe/*Fe+Se*Fe-Se" -o pbo:fese --reference-cell examples/FeSe_PbO.toml
x FeSe_FeTe_Janus_bilayer   chain "+Se*Fe-Te*Fe/-Te*Fe+Se*Fe" -o pbo:janus --reference-cell $C/FeSeTe_PbO.toml
x FeSe_polar_trilayer       chain "+Se*Fe@+x-Se*Fe@+x/+Se*Fe@+y-Se*Fe@+y/+Se*Fe@-x-Se*Fe@-x" -o pbo:polar --reference-cell examples/FeSe_PbO.toml
x FeSe_antipolar_bilayer    chain "+Se*Fe@+x-Se*Fe@-x/+Se*Fe@+y-Se*Fe@-y" -o pbo:antipolar --reference-cell examples/FeSe_PbO.toml

# The five MoS2 1H bilayers, to compare: equivalent or not.
T=$(mktemp -d)
$L materials -o OneH --atoms Mo,S -n 2 -e sandwich --output "$T" --reference-cell examples/MoS2_1H.toml 2>/dev/null
i=1
for f in "$T"/material_*.sandwich; do mv "$f" "$E/MoS2_1H_bilayer_$i.sandwich"; echo "MoS2_1H_bilayer_$i"; i=$((i + 1)); done
rmdir "$T"

# A heterostack: MoS2 on Janus WSSe (the first of its 12 materials).
T=$(mktemp -d)
$L hetero --kind OneH=Mo,S --kind Janus1H=W,S2,Se -n 2 --composition 1,1 -e sandwich \
  --output "$T" --reference-cell $C/MoS2_WSSe_hetero.toml >/dev/null 2>&1
mv "$T/hetero_n2_c1-1_000000.sandwich" "$E/MoS2_WSSe_hetero_bilayer.sandwich"
echo MoS2_WSSe_hetero_bilayer
rm -r "$T"
