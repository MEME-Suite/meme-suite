#!/bin/sh
# Per-part gcov line coverage of the MEME C unit tests in a scratch copy.
#   sh gcov.sh <scratch-dir> [part ...]     (default: all parts)
# env: CHECK_PREFIX=<prefix of libcheck>   PATH must provide node for `make`.
# The scratch dir is cloned from this repository (committed state), configured
# with --enable-serial and --coverage, built, and the tests are run with
# fork on (CK_FORK=yes, forced below): the forked test process writes the
# .gcda files when it exits. CK_FORK=no is not usable: init_meme sets global
# state, so datastructs_a, datastructs_b and startpoints abort and report 0%.
# The clone this script lives in is never configured or built.
set -eu
CK_FORK=yes
export CK_FORK
COV="-std=gnu89 -fno-common -Wall -Wno-unused -DUNIX -D__USE_FIXED_PROTOTYPES__ -O0 -g --coverage"
SCRATCH=$1
shift
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
UT=$REPO/src/unit-tests/meme
SCRATCH=$(mkdir -p "$SCRATCH" && cd "$SCRATCH" && pwd)
if [ ! -f "$SCRATCH/src/Makefile" ]; then
	rm -rf "$SCRATCH/tree"
	git clone -q "$REPO" "$SCRATCH/tree"
	git -C "$SCRATCH/tree" checkout -q "$(git -C "$REPO" rev-parse HEAD)"
	# the scratch copy of the tests may be newer than the committed ones
	cp -r "$UT/." "$SCRATCH/tree/src/unit-tests/meme/"
	cd "$SCRATCH/tree"
	./bootstrap >"$SCRATCH/bootstrap.log" 2>&1
	# configure.ac resets CFLAGS, so the coverage flags go on the make command line
	./configure --enable-serial --enable-build-libxml2 --enable-build-libxslt \
		>"$SCRATCH/configure.log" 2>&1
	make -j8 CFLAGS="$COV" LDFLAGS="--coverage" >"$SCRATCH/make.log" 2>&1
	touch "$SCRATCH/src.stamp"
fi
cd "$SCRATCH/tree/src"
[ -n "$*" ] && PARTS=$* || PARTS=$(cut -f1 "$UT/parts.txt")
for p in $PARTS; do
	find . -name '*.gcda' -delete
	cp -r "$UT/." unit-tests/meme/
	make unit-test-meme PARTS="$p" CFLAGS="$COV" LDFLAGS="--coverage" >"$SCRATCH/test_$p.log" 2>&1 || true
	grep -E "^[0-9]+%|Checks" "$SCRATCH/test_$p.log" || true
	echo "== coverage of part $p (lines executed per source file)"
	for f in $(awk -F'\t' -v p="$p" '$1==p{print $2}' "$UT/parts.txt"); do
		b=${f%.c}
		obj=
		for c in "meme-$b.o" ".libs/libcommon_la-$b.o" "libcommon_la-$b.o"; do
			[ -f "$c" ] && [ -f "${c%.o}.gcda" ] && { obj=$c; break; }
		done
		if [ -z "$obj" ]; then
			printf '%s\t0.00%% (no .gcda, never loaded)\n' "$f"
			continue
		fi
		gcov -n -o "$obj" "$f" 2>/dev/null | awk -v f="$f" '
			$0 ~ "^File .*[/]?" f "." {hit=1; next}
			hit && /^Lines executed/ {print f "\t" $0; hit=0}'
	done
done
