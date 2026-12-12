#!/data/data/com.termux/files/usr/bin/bash
# A lancer UNE fois dans Termux (installation longue : 20-40 min).
pkg update -y && pkg install -y python python-numpy python-scipy python-pandas matplotlib termux-api clang rust binutils
pip install astropy astroquery lightkurve
echo "OK. Lance : bash run_nuit.sh"
