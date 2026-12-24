#!/bin/bash
#
# Injects a field at an angle on a grid with an odd and with an even number of
# points. The pointing in the output must be that angle on both.
#
# Exit code:
#   0  => OK
#   1  => not OK
#   77 => skipped, because a Python interpreter with h5py is unavailable or
#         genesis4 was built without FFTW

set -u

srcdir="$(cd "$(dirname "$0")" && pwd)"

: "${GENESIS4:=$srcdir/../../build/genesis4}"
: "${PYTHON:=python3}"
: "${WORKDIR:=$PWD/genesis4-test-work}"

if [ ! -x "$GENESIS4" ] ; then
	echo "no genesis4 executable at $GENESIS4"
	exit 1
fi

work="$WORKDIR/farfield-pointing"
rm -rf "$work"
mkdir -p "$work" || exit 1
cp "$srcdir"/*.in "$srcdir"/*.lat "$work"/ || exit 1
cd "$work" || exit 1

# The case runs on a single rank and so needs no launcher.
for deck in odd even ; do
	echo "running $deck"
	if ! "$GENESIS4" "$deck.in" > "log_$deck.txt" 2>&1 ; then
		echo "genesis4 failed on $deck.in:"
		tail -20 "log_$deck.txt"
		echo "output files kept in $work"
		exit 1
	fi
done

if ! "$PYTHON" -c "import h5py, numpy" > /dev/null 2>&1 ; then
	echo "$PYTHON has no h5py or no numpy, skipping the comparison"
	exit 77
fi

echo
"$PYTHON" "$srcdir/compare.py" odd even
result=$?
if [ "$result" -eq 1 ] ; then
	echo "output files kept in $work"
fi
exit $result
