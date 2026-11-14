"""Helpers for the tomtom tests: running the program, writing MEME motif files,
and a short reference implementation of tomtom's scoring written from the
published method (Gupta et al. 2007, Genome Biology 8:R24), not from tomtom's
output.

The reference follows these definitions.

Column scores.  Each motif column is a probability vector after the pseudocount
((p * n + pseudo * bg) / (n + pseudo), n the integer part of nsites).  A column
score compares a query column with a target column: ed = -euclidean distance,
sandelin = 2 - squared distance, kullback = -symmetrised KL in log10, pearson
= Pearson correlation about 1/4, allr = the average log-likelihood ratio, blic
and llr = Bayesian log-likelihood scores with a one or five component Dirichlet
prior.

Shifting (default "complete" scoring).  Each query column's scores against all
target columns are shifted so their median is zero.  An unaligned query column
therefore scores zero.

Scaling.  Scores are mapped to integers 0..100 per query column in steps of
floor(100 / range) after subtracting floor(minimum).

P-values.  The columns of every target (and, with reverse complements, of every
reverse complement) form one pool.  The null model picks each aligned target
column independently and uniformly from the pool.  Without shifting
(-incomplete-scores) the p-value of an alignment is the probability that the sum
of its overlapped column scores is at least as large as the observed sum, and
the best alignment is the one with the smallest p-value.  With shifting the
score of an alignment is the sum over all query columns (unaligned columns
score zero), the p-value of a target is the probability that the best of all
alignments of a random target of that width scores at least as high, and
alignments are treated as independent.  All probabilities here are computed by
enumerating every choice of columns with exact fractions.

Q-values.  Benjamini-Hochberg (pi0 = 1, which tomtom uses below 101 matches)
over all matches including reverse complements.
"""

import itertools
import math
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, 'data')


# ---------------------------------------------------------------------------
# Locating the build
# ---------------------------------------------------------------------------

def _find_build_dir():
	"""The build directory: MEME_BUILD_DIR, else the first ancestor of this
	file or of the working directory that holds src/tomtom."""
	env = os.environ.get('MEME_BUILD_DIR')
	if env:
		return os.path.abspath(env)
	starts = [HERE, os.getcwd()]
	for start in starts:
		d = start
		for _ in range(8):
			if os.path.exists(os.path.join(d, 'src', 'tomtom')):
				return d
			d = os.path.dirname(d)
	# out of tree: tests/tomtom under the build directory mirrors the source
	cwd = os.getcwd()
	d = cwd
	for _ in range(8):
		if os.path.exists(os.path.join(d, 'src', 'tomtom')):
			return d
		d = os.path.dirname(d)
	return None


BUILD = _find_build_dir()
SRC_DIR = os.path.abspath(os.environ.get(
	'MEME_DIST_DIR', os.path.dirname(os.path.dirname(HERE))))
TOMTOM = os.environ.get('TOMTOM') or (
	os.path.join(BUILD, 'src', 'tomtom') if BUILD else None)

# When set, each test's tomtom runs write their gcov counters under their own
# GCOV_PREFIX directory here, which gives per-test coverage.
_GCOV_ROOT = os.environ.get('TOMTOM_TEST_GCOV_ROOT')
_current_test = [None]


def tomtom_env():
	"""The environment the program needs to find its helper programs."""
	env = dict(os.environ)
	env['MEME_INTERNAL_TESTING'] = '1'
	if BUILD:
		src = os.path.join(BUILD, 'src')
		scripts = os.path.join(BUILD, 'scripts')
		env['MEME_BIN_DIRS'] = src + ':' + scripts
		env['MEME_LIBEXEC_DIR'] = src
		env['MEME_BIN_DIR'] = src
		env['MEME_SECONDARY_BIN_DIR'] = src
		env['MEME_SCRIPT_DIR'] = scripts
		env['MEME_DATA_DIR'] = os.path.join(BUILD, 'etc')
		env['MEME_DIST_DIR'] = SRC_DIR
		env['PYTHONPATH'] = (os.path.join(SRC_DIR, 'scripts') +
			(':' + env['PYTHONPATH'] if env.get('PYTHONPATH') else ''))
	return env


class Result(object):
	def __init__(self, returncode, stdout, stderr, outdir):
		self.returncode = returncode
		self.stdout = stdout
		self.stderr = stderr
		self.outdir = outdir

	def read(self, name):
		with open(os.path.join(self.outdir, name)) as f:
			return f.read()

	def exists(self, name):
		return os.path.exists(os.path.join(self.outdir, name))


def run_tomtom(args, cwd=None, stdin=None, timeout=300):
	"""Run tomtom with ARGS; return a Result.  The output directory is not
	chosen here: callers pass -oc themselves or -text."""
	env = tomtom_env()
	if _GCOV_ROOT and _current_test[0]:
		d = os.path.join(_GCOV_ROOT, re.sub(r'[^A-Za-z0-9_.]', '_', _current_test[0]))
		os.makedirs(d, exist_ok=True)
		env['GCOV_PREFIX'] = d
	p = subprocess.run([TOMTOM] + [str(a) for a in args], cwd=cwd, env=env,
		input=stdin, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
		universal_newlines=True, timeout=timeout)
	return Result(p.returncode, p.stdout, p.stderr, None)


class TomtomCase(unittest.TestCase):
	"""Base class: a scratch directory per test and the helper methods."""

	@classmethod
	def setUpClass(cls):
		if TOMTOM is None or not os.path.exists(TOMTOM):
			if os.environ.get('MEME_BUILD_DIR'):
				raise RuntimeError('tomtom is not built in ' + os.environ['MEME_BUILD_DIR'])
			raise unittest.SkipTest('tomtom is not built (set MEME_BUILD_DIR)')

	def setUp(self):
		_current_test[0] = self.id()
		self.tmp = tempfile.mkdtemp(prefix='tomtom-test-')
		self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

	def path(self, *parts):
		return os.path.join(self.tmp, *parts)

	def run_tt(self, args, outdir=None, stdin=None, **kw):
		"""Run tomtom writing to a fresh output dir (unless -text or -o/-oc
		is already in ARGS)."""
		args = list(args)
		if outdir is None and '-text' not in args and '-o' not in args and '-oc' not in args:
			outdir = self.path('out')
			args = ['-oc', outdir] + args
		elif outdir is not None:
			args = ['-oc', outdir] + args
		cwd = kw.pop('cwd', self.tmp)
		res = run_tomtom(args, cwd=cwd, stdin=stdin, **kw)
		for flag in ('-oc', '-o'):
			if flag in args and args.index(flag) + 1 < len(args):
				outdir = os.path.join(cwd, str(args[args.index(flag) + 1]))
		res.outdir = outdir
		return res

	def write(self, name, text):
		p = self.path(name)
		with open(p, 'w') as f:
			f.write(text)
		return p

	def meme(self, name, motifs, **kw):
		p = self.path(name)
		write_meme(p, motifs, **kw)
		return p

	def copy_data(self, name):
		dst = self.path(os.path.basename(name))
		shutil.copy(os.path.join(DATA, name), dst)
		return dst


# ---------------------------------------------------------------------------
# MEME files
# ---------------------------------------------------------------------------

def write_meme(path, motifs, alphabet='ACGT', bg=None, strands='+ -',
		version=4, header_extra=''):
	"""Write a minimal MEME text file.  MOTIFS is a list of dicts with id, rows
	(list of probability lists), nsites (default 20) and optional alt and url.
	BG is a list of letter frequencies or None."""
	lines = ['MEME version %d' % version, '']
	if alphabet in ('ACGT', 'ACGU', 'ACDEFGHIKLMNPQRSTVWY'):
		lines += ['ALPHABET= ' + alphabet, '']
	if strands:
		lines += ['strands: ' + strands, '']
	if bg is not None:
		lines.append('Background letter frequencies')
		lines.append(' '.join('%s %.6f' % (a, b) for a, b in zip(alphabet, bg)))
		lines.append('')
	if header_extra:
		lines.append(header_extra)
	for m in motifs:
		rows = m['rows']
		name = m['id'] + (' ' + m['alt'] if m.get('alt') else '')
		lines.append('MOTIF ' + name)
		lines.append('letter-probability matrix: alength= %d w= %d nsites= %s E= 0' % (
			len(rows[0]), len(rows), m.get('nsites', 20)))
		for r in rows:
			lines.append(' '.join('%.6f' % x for x in r))
		if m.get('url'):
			lines.append('URL ' + m['url'])
		lines.append('')
	with open(path, 'w') as f:
		f.write('\n'.join(lines) + '\n')


class Rng(object):
	"""A small linear congruential generator so the random motifs are the same
	on every platform and Python version (random.Random is stable too, but this
	keeps the data independent of both)."""

	def __init__(self, seed):
		self.s = seed & 0x7fffffff

	def next(self):
		self.s = (1103515245 * self.s + 12345) & 0x7fffffff
		return self.s / float(0x80000000)


def random_motifs(prefix, count, widths, seed, alen=4, nsites=20, peaked=True):
	"""Motifs with columns drawn from a few peaked profiles, probabilities in
	multiples of 0.01 that sum to 1 (so the written file is exact)."""
	rng = Rng(seed)
	out = []
	for i in range(count):
		w = widths[i % len(widths)]
		rows = []
		for _ in range(w):
			raw = [1 + int(rng.next() * 30) ** 2 // (3 if peaked else 30) for _ in range(alen)]
			tot = sum(raw)
			ints = [max(1, int(100 * r / tot)) for r in raw]
			ints[ints.index(max(ints))] += 100 - sum(ints)
			rows.append([x / 100.0 for x in ints])
		out.append({'id': '%s%d' % (prefix, i + 1), 'rows': rows, 'nsites': nsites})
	return out


# ---------------------------------------------------------------------------
# Reference implementation
# ---------------------------------------------------------------------------

DNA_COMPLEMENT = [3, 2, 1, 0]


def pseudo_apply(rows, nsites, pseudo, bg):
	n = int(nsites)
	return [[(p * n + pseudo * bg[j]) / (n + pseudo) for j, p in enumerate(r)]
		for r in rows]


def symmetrical(bg):
	"""A DNA background averaged with its complement."""
	return [(bg[i] + bg[DNA_COMPLEMENT[i]]) / 2.0 for i in range(4)]


def reverse_complement(rows):
	return [[r[DNA_COMPLEMENT[j]] for j in range(4)] for r in reversed(rows)]


def _sq(x):
	return x * x


def score_ed(q, t, **kw):
	return -math.sqrt(sum(_sq(a - b) for a, b in zip(q, t)))


def score_sandelin(q, t, **kw):
	return 2 - sum(_sq(a - b) for a, b in zip(q, t))


def score_kullback(q, t, **kw):
	return -sum((a * math.log10(a / b) + b * math.log10(b / a)) / 2.0 for a, b in zip(q, t))


def score_pearson(q, t, **kw):
	xb = 1.0 / len(q)
	yb = 1.0 / len(t)
	num = sum((a - xb) * (b - yb) for a, b in zip(q, t))
	d1 = sum(_sq(a - xb) for a in q)
	d2 = sum(_sq(b - yb) for b in t)
	den = math.sqrt(d1 * d2)
	return num / den if den != 0 else 0.0


def score_allr(q, t, nq=0, nt=0, bg=None, **kw):
	num = sum(nt * b * math.log(a / g) + nq * a * math.log(b / g)
		for a, b, g in zip(q, t, bg))
	den = sum(nq * a + nt * b for a, b in zip(q, t))
	return num / den


_HYPERS = [[5, 1, 1, 1], [1, 5, 1, 1], [1, 1, 5, 1], [1, 1, 1, 5], [2, 2, 2, 2]]


def _dirichlet_source(counts, ncomp):
	"""Posterior-mean frequency estimate under a mixture of Dirichlet priors:
	one component with all hyperparameters 1, or the five components above with
	weights from the Dirichlet-multinomial marginal likelihood."""
	if ncomp == 1:
		tot = sum(counts) + 4
		return [(c + 1) / tot for c in counts]
	n = sum(counts)
	logs = []
	for h in _HYPERS:
		hs = sum(h)
		ll = math.lgamma(hs) - math.lgamma(n + hs)
		for c, hh in zip(counts, h):
			ll += math.lgamma(hh + c) - math.lgamma(hh)
		logs.append(math.log(1.0 / 5) + ll)
	m = max(logs)
	w = [math.exp(x - m) for x in logs]
	sw = sum(w)
	w = [x / sw for x in w]
	out = [0.0] * 4
	for wk, h in zip(w, _HYPERS):
		d = n + sum(h)
		for i in range(4):
			out[i] += wk * (counts[i] + h[i]) / d
	return out


def _blic(q, t, nq, nt, bg, ncomp, with_bg):
	qc = [nq * x for x in q]
	tc = [nt * x for x in t]
	cc = [a + b for a, b in zip(qc, tc)]
	qs = _dirichlet_source(qc, ncomp)
	ts = _dirichlet_source(tc, ncomp)
	cs = _dirichlet_source(cc, ncomp)
	mult = 2 if with_bg else 1
	first = sum(mult * c * math.log(s) for c, s in zip(cc, cs))
	second = sum(c * math.log(s) for c, s in zip(qc, qs))
	third = sum(c * math.log(s) for c, s in zip(tc, ts))
	fourth = sum(c * math.log(g) for c, g in zip(cc, bg)) if with_bg else 0.0
	return first - (second + third + fourth)


def score_blic1(q, t, nq=0, nt=0, bg=None, **kw):
	return _blic(q, t, nq, nt, bg, 1, True)


def score_blic5(q, t, nq=0, nt=0, bg=None, **kw):
	return _blic(q, t, nq, nt, bg, 5, True)


def score_llr1(q, t, nq=0, nt=0, bg=None, **kw):
	return _blic(q, t, nq, nt, bg, 1, False)


def score_llr5(q, t, nq=0, nt=0, bg=None, **kw):
	return _blic(q, t, nq, nt, bg, 5, False)


SCORERS = {
	'ed': score_ed, 'sandelin': score_sandelin, 'kullback': score_kullback,
	'pearson': score_pearson, 'allr': score_allr, 'blic1': score_blic1,
	'blic5': score_blic5, 'llr1': score_llr1, 'llr5': score_llr5,
}
DNA_ONLY = ('blic1', 'blic5', 'llr1', 'llr5')


def nint(x):
	return int(x + 0.5) if x >= 0 else int(x - 0.5)


def float32(x):
	return struct.unpack('f', struct.pack('f', x))[0]


def column_scores(query, targets, dist, bg, pseudo, rc=True):
	"""Raw score matrix [query column][target column] against the pool of
	target columns (forward then reverse complement for each target).  Returns
	(matrix, target_entries) where an entry is (target dict, strand, rows)."""
	qrows = pseudo_apply(query['rows'], query.get('nsites', 20), pseudo, bg)
	entries = []
	for t in targets:
		trows = pseudo_apply(t['rows'], t.get('nsites', 20), pseudo, bg)
		entries.append((t, '+', trows))
		if rc:
			entries.append((t, '-', reverse_complement(trows)))
	f = SCORERS[dist]
	nq = float(query.get('nsites', 20))
	mat = [[] for _ in qrows]
	for t, strand, trows in entries:
		nt = float(t.get('nsites', 20))
		for tr in trows:
			for qi, qr in enumerate(qrows):
				mat[qi].append(f(qr, tr, nq=nq, nt=nt, bg=bg))
	return mat, entries


def _shift(mat):
	T = len(mat[0])
	i1 = int(math.floor(0.5 * T)) - 1
	i2 = int(math.ceil(0.5 * T)) - 1
	if i1 < 0:
		i1 = 0
	if i2 < i1:
		i2 = i1
	out = []
	for row in mat:
		s = sorted(row)
		q = (s[i1] + s[i2]) / 2.0
		out.append([x - q for x in row])
	return out


class Unsuitable(Exception):
	"""A scaled score lands within 1e-6 of a rounding boundary, so the last bit
	of the floating-point score decides the integer and the reference cannot be
	compared across platforms; callers pick other motifs."""


def _scale(mat):
	flat = [x for r in mat for x in r]
	small, large = min(flat), max(flat)
	if large == small:
		small = large - 1
	offset = math.floor(small)
	scale = math.floor(100 / (large - offset))
	for x in flat:
		if abs(abs((x - offset) * scale) % 1.0 - 0.5) < 1e-6:
			raise Unsuitable('a scaled score is at a rounding boundary')
	return [[nint((x - offset) * scale) for x in r] for r in mat], offset, scale


def _convolve(cnt, row):
	"""Add one more uniform pick from the values of ROW to a Counter of sums."""
	vals = Counter(row)
	nxt = Counter()
	for s, c in cnt.items():
		for v, m in vals.items():
			nxt[s + v] += c * m
	return nxt


def _sum_dist(rows_scores, cols):
	"""Counter of sums when each of the listed query rows picks a column
	uniformly (enumerated, not convolved)."""
	cnt = Counter()
	vals = [[rows_scores[r][c] for c in range(cols)] for r in range(len(rows_scores))]
	for combo in itertools.product(*vals):
		cnt[sum(combo)] += 1
	return cnt


def configurations(w, L, internal=False, min_overlap=1):
	"""Candidate (configuration, offset, overlap, first query column, last query
	column, first target column) in the order tomtom tries them."""
	start, end = 1, w + L - 1
	if internal:
		start, end = (w, L) if w < L else (L, w)
	elif min_overlap > 1:
		mo = min(min_overlap, w, L)
		start, end = mo, w + L - mo
	out = []
	for c in range(start, end + 1):
		if c <= w:
			qc, tc = w - c, 0
		else:
			qc, tc = 0, c - w
		first = qc
		n = 0
		while True:
			n += 1
			qc += 1
			tc += 1
			if not (qc < w and tc < L):
				break
		out.append((c, c - w, n, first, tc - n))
	return out


def reference_matches(query, targets, dist='ed', bg=(0.25,) * 4, pseudo=0.1,
		rc=True, complete=True, internal=False, min_overlap=1):
	"""All matches of QUERY against TARGETS: a list of dicts with target id,
	strand, offset, overlap, p, e, q for every target and strand, sorted by
	tomtom's order (p, larger overlap, target order, strand then id)."""
	bg = list(bg)
	mat, entries = column_scores(query, targets, dist, bg, pseudo, rc)
	w = len(mat)
	T = len(mat[0])
	norient = 2 if rc else 1
	if complete:
		mat = _shift(mat)
	smat, offset, scale = _scale(mat)
	off_scale = int(offset * scale)

	# the null distribution for each query-column range, by enumeration
	dists = {}

	def dist_for(a, b):
		if (a, b) not in dists:
			if T ** (b - a + 1) <= 200000 or b == a:
				dists[(a, b)] = _sum_dist(smat[a:b + 1], T)
			else:
				dists[(a, b)] = _convolve(dist_for(a, b - 1), smat[b])
		return dists[(a, b)]

	# complete: distribution of the best alignment score for each target width
	best_cache = {}

	def best_p(score, L):
		key = L
		if key not in best_cache:
			prods = {}
			# alignment i: the same set of (start, end) as tomtom's loop
			aligns = []
			for i in range(w + L - 1):
				if i < w:
					st = w - i - 1
					en = min(w, st + L) - 1
				else:
					st = 0
					en = min(w, L + w - i - 1) - 1
				aligns.append((st, en))
			best_cache[key] = aligns
		aligns = best_cache[key]
		# P(max >= score) = 1 - prod over alignments P(S_a < score)^norient
		prod = Fraction(1)
		for st, en in aligns:
			k = en - st + 1
			d = dist_for(st, en)
			total = T ** k
			# comparable score of this alignment is its sum minus (w-k)*off_scale
			thr = score + (w - k) * off_scale
			below = sum(c for s, c in d.items() if s < thr)
			prod *= Fraction(below, total) ** norient
		return 1 - prod

	matches = []
	ncols_before = 0
	nt_orig = len(targets)
	for idx, (t, strand, trows) in enumerate(entries):
		L = len(trows)
		best = None
		for (c, off, ov, qa, ta) in configurations(w, L, internal, min_overlap):
			qb = qa + ov - 1
			tsum = sum(smat[qa + j][ncols_before + ta + j] for j in range(ov))
			if complete:
				val = -nint(tsum + ov * off_scale)  # tomtom minimises this
				key = val
			else:
				d = dist_for(qa, qb)
				total = T ** ov
				key = Fraction(sum(cn for s, cn in d.items() if s >= tsum), total)
			if best is not None and key == best[0] and not complete:
				# equal probabilities computed from different tables can differ
				# in the last bit in tomtom, so which alignment wins is not defined
				raise Unsuitable('two alignments of one target have equal p-values')
			if best is None or key < best[0] or (key == best[0] and best[3] < ov):
				best = (key, off, c, ov)
		key, off, c, ov = best
		if complete:
			score = -key - w * off_scale
			p = float(float32(float(best_p(score, L))))
			e = float32(float(best_p(score, L))) * (len(entries)) / norient
		else:
			pf = float(key)
			n = len(configurations(w, L, internal, min_overlap)) * norient
			if pf * n < 0.001:
				p = pf * n
			else:
				p = 1.0 - (1.0 - pf) ** n
			e = p * (len(entries) // 2 if rc else len(entries))
		matches.append({'target': t['id'], 'strand': strand, 'offset': off,
			'overlap': ov, 'p': p, 'e': e, 'index': idx, 'rows': trows,
			'L': L})
		ncols_before += L
	# sort like tomtom_match_compare
	matches.sort(key=lambda m: (m['p'], -m['overlap'], 0, m['strand'] + m['target']))
	# Benjamini-Hochberg q-values
	m = len(matches)
	fdr = [min(1.0, x['p'] * m / (i + 1)) for i, x in enumerate(matches)]
	q = list(fdr)
	for i in range(m - 2, -1, -1):
		if q[i + 1] < q[i]:
			q[i] = q[i + 1]
	for mt, qv in zip(matches, q):
		mt['q'] = qv
	return matches


def parse_meme(path):
	"""Motifs (id, rows, nsites) from a MEME text file with letter-probability
	matrices."""
	motifs = []
	cur = None
	with open(path) as f:
		lines = f.read().split('\n')
	i = 0
	while i < len(lines):
		ln = lines[i]
		if ln.startswith('MOTIF'):
			cur = {'id': ln.split()[1], 'rows': [], 'nsites': 20}
			motifs.append(cur)
		elif ln.startswith('letter-probability matrix'):
			m = re.search(r'w=\s*(\d+)', ln)
			ns = re.search(r'nsites=\s*([0-9.]+)', ln)
			if ns:
				cur['nsites'] = float(ns.group(1))
			for j in range(int(m.group(1))):
				i += 1
				cur['rows'].append([float(x) for x in lines[i].split()])
		i += 1
	return motifs


def consensus(rows, letters='ACGT'):
	out = ''
	for r in rows:
		best = 0
		mx = struct.unpack('f', struct.pack('f', r[0]))[0]
		for j in range(1, len(r)):
			v = struct.unpack('f', struct.pack('f', r[j]))[0]
			if v > mx:
				mx = v
				best = j
		out += letters[best]
	return out


def reference_rows(query, targets, thresh=0.5, use_evalue=False, **kw):
	"""The rows tomtom prints: for each target (best strand only) the
	significant matches, as dicts."""
	matches = reference_matches(query, targets, **kw)
	seen = set()
	rows = []
	for m in matches:
		val = m['e'] if use_evalue else m['q']
		if val > thresh:
			break
		if m['target'] in seen:
			continue
		seen.add(m['target'])
		rows.append(m)
	return rows


# ---------------------------------------------------------------------------
# Output parsing
# ---------------------------------------------------------------------------

TSV_HEADER = ['Query_ID', 'Target_ID', 'Optimal_offset', 'p-value', 'E-value',
	'q-value', 'Overlap', 'Query_consensus', 'Target_consensus', 'Orientation']


def parse_tsv(text):
	"""(header, rows, comments) of a tomtom.tsv; rows are lists of strings."""
	lines = text.split('\n')
	header = lines[0].split('\t')
	rows, comments = [], []
	for ln in lines[1:]:
		if ln.startswith('#'):
			comments.append(ln)
		elif ln.strip():
			rows.append(ln.split('\t'))
	return header, rows, comments


def parse_column_scores(text):
	"""Parse the -column-scores matrix: blocks separated by blank lines, one
	block per target column holding one value per query column."""
	blocks, cur = [], []
	for ln in text.split('\n'):
		if ln.strip() == '':
			if cur:
				blocks.append(cur)
				cur = []
		else:
			cur.append(float(ln))
	if cur:
		blocks.append(cur)
	return blocks


def read_text(path):
	with open(path) as f:
		return f.read()


def close(a, b, rel=2e-5, absol=1e-9):
	return abs(a - b) <= max(absol, rel * max(abs(a), abs(b)))


def dataset(dist, complete, rc, nq=2, nt=5, qw=(2, 3), tw=(2, 3, 4),
		bg=(0.25,) * 4, pseudo=0.1, first_seed=1, **refkw):
	"""Seeded random query and target motif sets (deterministic) whose scaled
	scores avoid rounding boundaries; returns (queries, targets)."""
	for seed in range(first_seed, first_seed + 2000):
		Q = random_motifs('q', nq, list(qw), seed)
		T = random_motifs('t', nt, list(tw), seed + 5000)
		try:
			for q in Q:
				reference_matches(q, T, dist=dist, bg=bg, pseudo=pseudo, rc=rc,
					complete=complete, **refkw)
		except Unsuitable:
			continue
		return Q, T
	raise RuntimeError('no suitable dataset found for %s' % dist)
