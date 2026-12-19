"""Column scores of every tomtom comparison function.

The raw score matrix (query columns by target columns, before shifting and
scaling) is written by the developer option -column-scores.  Expected values
come from hand arithmetic on small columns and from the reference
implementation in tomtom_testlib (written from the published formulas).
"""

import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tomtom_testlib as L

ALL_DISTS = ['allr', 'ed', 'kullback', 'pearson', 'sandelin', 'blic1', 'blic5', 'llr1', 'llr5']


def motif(i, rows, nsites=20):
	return {'id': i, 'rows': rows, 'nsites': nsites}


class ColumnScoreCase(L.TomtomCase):

	def column_scores(self, queries, targets, qid, dist, rc=False, pseudo=0.0,
			extra=(), qkw=None, tkw=None):
		"""Run tomtom for the query QID and return (blocks, stdout): the
		column-score file parsed into one list per target column."""
		q = self.meme('q.meme', queries, **(qkw or {}))
		t = self.meme('t.meme', targets, **(tkw or {}))
		cs = self.path('cs.txt')
		args = ['-text', '-dist', dist, '-m', qid, '-thresh', '5', '-evalue',
			'-motif-pseudo', repr(pseudo), '-column-scores', cs]
		if not rc:
			args.append('-norc')
		args += list(extra) + [q, t]
		res = self.run_tt(args)
		self.assertEqual(res.returncode, 0, res.stderr)
		with open(cs) as f:
			return L.parse_column_scores(f.read()), res

	def assert_scores(self, blocks, expected, places=6, rel=None):
		"""EXPECTED is [query column][target column]; BLOCKS has one list per
		target column holding the query columns."""
		self.assertEqual(len(blocks), len(expected[0]))
		for t, block in enumerate(blocks):
			self.assertEqual(len(block), len(expected))
			for q, v in enumerate(block):
				msg = 'query column %d, target column %d' % (q, t)
				if rel is None:
					self.assertAlmostEqual(v, expected[q][t], places=places, msg=msg)
				else:
					self.assertTrue(L.close(v, expected[q][t], rel=rel, absol=2e-5),
						'%s: %r != %r' % (msg, v, expected[q][t]))


class HandComputedScores(ColumnScoreCase):
	"""Scores of single columns worked out by hand."""

	A = [0.7, 0.1, 0.1, 0.1]
	T = [0.1, 0.1, 0.1, 0.7]
	U = [0.25, 0.25, 0.25, 0.25]

	def one(self, dist, q, t, **kw):
		blocks, _ = self.column_scores([motif('q', [q])], [motif('t', [t])], 'q', dist, **kw)
		self.assertEqual(len(blocks), 1)
		self.assertEqual(len(blocks[0]), 1)
		return blocks[0][0]

	def test_ed_identical_columns_score_zero(self):
		"""Euclidean distance of a column with itself is 0, reported as -0."""
		self.assertAlmostEqual(self.one('ed', self.A, self.A), 0.0, places=7)

	def test_ed_is_negative_euclidean_distance(self):
		"""(.7,.1,.1,.1) vs (.1,.1,.1,.7): sqrt(.6^2 + .6^2) = 0.8485281."""
		self.assertAlmostEqual(self.one('ed', self.A, self.T), -math.sqrt(0.72), places=6)

	def test_ed_against_uniform(self):
		"""(.7,.1,.1,.1) vs uniform: sqrt(.45^2 + 3 * .15^2) = sqrt(0.27)."""
		self.assertAlmostEqual(self.one('ed', self.A, self.U), -math.sqrt(0.27), places=6)

	def test_sandelin_is_two_minus_squared_distance(self):
		"""2 - 0.72 = 1.28 for the pair above."""
		self.assertAlmostEqual(self.one('sandelin', self.A, self.T), 1.28, places=6)

	def test_sandelin_identical_columns_score_two(self):
		self.assertAlmostEqual(self.one('sandelin', self.A, self.A), 2.0, places=6)

	def test_pearson_identical_columns_score_one(self):
		"""Correlation of a column with itself is 1."""
		self.assertAlmostEqual(self.one('pearson', self.A, self.A), 1.0, places=6)

	def test_pearson_of_opposed_columns(self):
		"""Deviations from 1/4 are (.45,-.15,-.15,-.15) and (-.15,-.15,-.15,.45):
		the products sum to -.0675 + .0225 + .0225 - .0675 = -.09 and each
		squared norm is .2025 + 3 * .0225 = .27, so the score is -.09 / .27."""
		self.assertAlmostEqual(self.one('pearson', self.A, self.T), -1.0 / 3, places=6)

	def test_pearson_uniform_column_scores_zero(self):
		"""A uniform column has zero variance and tomtom scores it 0."""
		self.assertAlmostEqual(self.one('pearson', self.U, self.A), 0.0, places=7)

	def test_kullback_is_negative_symmetrised_divergence_in_log10(self):
		"""(.4,.1,.1,.4) vs (.1,.4,.4,.1): each letter contributes
		(.3 * log10(4)) / 2, four letters, negated: -0.6 * log10(4)."""
		q = [0.4, 0.1, 0.1, 0.4]
		t = [0.1, 0.4, 0.4, 0.1]
		self.assertAlmostEqual(self.one('kullback', q, t), -0.6 * math.log10(4), places=6)

	def test_kullback_identical_columns_score_zero(self):
		self.assertAlmostEqual(self.one('kullback', self.A, self.A), 0.0, places=7)

	def test_allr_of_identical_column_with_uniform_background(self):
		"""With equal site counts n and identical columns p, the numerator is
		2 n sum p ln(p / .25) and the denominator 2 n, so the score is
		sum p ln(p / .25) = 2 (.4 ln 1.6) + 2 (.1 ln .4)."""
		p = [0.4, 0.1, 0.1, 0.4]
		expected = 2 * 0.4 * math.log(1.6) + 2 * 0.1 * math.log(0.4)
		self.assertAlmostEqual(self.one('allr', p, p), expected, places=6)

	def test_allr_weights_by_site_counts(self):
		"""Numerator: n_t sum p_t ln(p_q / bg) + n_q sum p_q ln(p_t / bg),
		denominator n_q + n_t, with n_q = 30 and n_t = 10."""
		pq = [0.4, 0.1, 0.1, 0.4]
		pt = [0.1, 0.4, 0.4, 0.1]
		num = 10 * sum(t * math.log(q / 0.25) for q, t in zip(pq, pt)) + \
			30 * sum(q * math.log(t / 0.25) for q, t in zip(pq, pt))
		blocks, _ = self.column_scores([motif('q', [pq], 30)], [motif('t', [pt], 10)],
			'q', 'allr')
		self.assertAlmostEqual(blocks[0][0], num / 40.0, places=6)

	def test_blic1_of_two_columns_with_equal_counts(self):
		"""For identical columns the common source is the same estimate as the
		two individual sources, so first_term = 2 * (n_q + n_t) * sum f ln f
		over the common frequencies f; the score is that minus
		(n_q sum f_q ln f_q + n_t sum f_t ln f_t + (n_q + n_t) sum f ln .25),
		worked out here directly from the Dirichlet(1,1,1,1) estimate
		(c + 1) / (n + 4)."""
		p = [0.4, 0.1, 0.1, 0.4]
		n = 20
		counts = [n * x for x in p]
		src = [(c + 1) / (n + 4.0) for c in counts]
		common = [(2 * c + 1) / (2 * n + 4.0) for c in counts]
		first = sum(2 * 2 * c * math.log(s) for c, s in zip(counts, common))
		second = sum(c * math.log(s) for c, s in zip(counts, src)) * 2
		fourth = sum(2 * c * math.log(0.25) for c in counts)
		expected = first - (second + fourth)
		self.assertAlmostEqual(self.one('blic1', p, p), expected, places=5)

	def test_llr1_drops_the_background_term(self):
		"""llr1 is blic1 without the factor 2 on the first term and without the
		background term: sum c ln(common) - (sum q ln qsrc + sum t ln tsrc)."""
		pq = [0.4, 0.1, 0.1, 0.4]
		pt = [0.1, 0.4, 0.4, 0.1]
		n = 20
		qc = [n * x for x in pq]
		tc = [n * x for x in pt]
		cc = [a + b for a, b in zip(qc, tc)]
		src = lambda c: [(x + 1) / (sum(c) + 4.0) for x in c]
		expected = sum(c * math.log(s) for c, s in zip(cc, src(cc)))
		expected -= sum(c * math.log(s) for c, s in zip(qc, src(qc)))
		expected -= sum(c * math.log(s) for c, s in zip(tc, src(tc)))
		self.assertAlmostEqual(self.one('llr1', pq, pt), expected, places=5)

	def test_scores_are_symmetric_for_symmetric_functions(self):
		"""ed, sandelin, pearson, kullback and the llr/blic scores with equal
		counts do not depend on which motif is the query."""
		for dist in ('ed', 'sandelin', 'pearson', 'kullback', 'llr1', 'blic1'):
			a = self.one(dist, [0.4, 0.3, 0.2, 0.1], [0.1, 0.2, 0.3, 0.4])
			b = self.one(dist, [0.1, 0.2, 0.3, 0.4], [0.4, 0.3, 0.2, 0.1])
			self.assertAlmostEqual(a, b, places=6, msg=dist)


class ScoresAgainstReference(ColumnScoreCase):
	"""Every function, with and without reverse complements, on random motifs
	of different widths compared with the reference implementation."""


def _make_reference_test(dist, rc):
	def test(self):
		Q = L.random_motifs('q', 2, [3, 2], 31)
		T = L.random_motifs('t', 4, [2, 3, 4, 1], 32)
		blocks, _ = self.column_scores(Q, T, 'q1', dist, rc=rc, pseudo=0.1)
		expected, _ = L.column_scores(Q[0], T, dist, [0.25] * 4, 0.1, rc)
		self.assert_scores(blocks, expected)
	test.__doc__ = ('%s column scores of a 3-column query against four targets of '
		'widths 2, 3, 4 and 1 %s equal the reference.' % (
			dist, 'with reverse complements' if rc else 'on the forward strand'))
	return test


for _dist in ALL_DISTS:
	for _rc in (False, True):
		setattr(ScoresAgainstReference, 'test_%s_%s' % (_dist, 'rc' if _rc else 'forward'),
			_make_reference_test(_dist, _rc))


class ScoreInputs(ColumnScoreCase):
	"""How the motif files, the pseudocount and the background reach the scores."""

	def test_pseudocount_default_is_point_one(self):
		"""Without -motif-pseudo the pseudocount is 0.1, so scores equal the
		reference run with 0.1."""
		Q = [motif('q', [[0.7, 0.1, 0.1, 0.1]])]
		T = [motif('t', [[0.1, 0.1, 0.1, 0.7]])]
		q = self.meme('q.meme', Q)
		t = self.meme('t.meme', T)
		cs = self.path('cs.txt')
		res = self.run_tt(['-text', '-norc', '-thresh', '5', '-evalue', '-column-scores', cs, q, t])
		self.assertEqual(res.returncode, 0, res.stderr)
		with open(cs) as f:
			blocks = L.parse_column_scores(f.read())
		expected, _ = L.column_scores(Q[0], T, 'ed', [0.25] * 4, 0.1, False)
		self.assert_scores(blocks, expected)

	def test_pseudocount_option_changes_scores(self):
		"""A pseudocount of 5 on 20 sites moves the columns toward the background
		by 5/25, so the ed score equals the reference computed with 5."""
		Q = [motif('q', [[0.7, 0.1, 0.1, 0.1]])]
		T = [motif('t', [[0.1, 0.1, 0.1, 0.7]])]
		blocks, _ = self.column_scores(Q, T, 'q', 'ed', pseudo=5.0)
		expected, _ = L.column_scores(Q[0], T, 'ed', [0.25] * 4, 5.0, False)
		self.assert_scores(blocks, expected)
		# each probability moves 5/25 of the way to .25, shrinking every difference to 20/25
		self.assertAlmostEqual(blocks[0][0], -math.sqrt(0.72) * 20 / 25, places=6)

	def test_pseudocount_uses_integer_part_of_nsites(self):
		"""The pseudocount arithmetic uses int(nsites): 20.9 behaves like 20."""
		Q = [motif('q', [[0.7, 0.1, 0.1, 0.1]], nsites='20.9')]
		T = [motif('t', [[0.1, 0.1, 0.1, 0.7]])]
		blocks, _ = self.column_scores(Q, T, 'q', 'ed', pseudo=5.0)
		expected, _ = L.column_scores({'rows': Q[0]['rows'], 'nsites': 20}, T, 'ed',
			[0.25] * 4, 5.0, False)
		self.assert_scores(blocks, expected)

	def test_reverse_complement_columns_follow_the_forward_columns(self):
		"""With strands, each target contributes its columns and then the
		reverse complement (columns reversed, A<->T and C<->G swapped).  The
		query (.1,.2,.6,.1) matches the first column of the reverse complement
		of rows ((.7,.1,.1,.1), (.1,.6,.2,.1)) exactly."""
		Q = [motif('q', [[0.1, 0.2, 0.6, 0.1]])]
		T = [motif('t', [[0.7, 0.1, 0.1, 0.1], [0.1, 0.6, 0.2, 0.1]])]
		blocks, _ = self.column_scores(Q, T, 'q', 'ed', rc=True)
		self.assertEqual(len(blocks), 4)
		self.assertAlmostEqual(blocks[2][0], 0.0, places=7)
		for b in (0, 1, 3):
			self.assertLess(blocks[b][0], -0.1)

	def test_norc_has_only_forward_columns(self):
		Q = [motif('q', [[0.1, 0.2, 0.6, 0.1]])]
		T = [motif('t', [[0.7, 0.1, 0.1, 0.1], [0.1, 0.6, 0.2, 0.1]])]
		blocks, _ = self.column_scores(Q, T, 'q', 'ed', rc=False)
		self.assertEqual(len(blocks), 2)

	def test_allr_background_from_file_is_made_symmetric(self):
		"""-bfile frequencies are averaged with their complement (A,T and C,G)
		before use, so the allr scores equal the reference with
		A=T=.05 and C=G=.45."""
		bgfile = self.write('bg.txt', 'A 0.05\nC 0.4\nG 0.5\nT 0.05\n')
		Q = L.random_motifs('q', 1, [2], 41)
		T = L.random_motifs('t', 2, [2, 3], 42)
		bg = L.symmetrical([0.05, 0.4, 0.5, 0.05])
		blocks, _ = self.column_scores(Q, T, 'q1', 'allr', pseudo=0.1,
			extra=['-bfile', bgfile])
		expected, _ = L.column_scores(Q[0], T, 'allr', bg, 0.1, False)
		self.assert_scores(blocks, expected, rel=2e-4)

	def test_blic_background_from_file(self):
		bgfile = self.write('bg.txt', 'A 0.05\nC 0.4\nG 0.5\nT 0.05\n')
		Q = L.random_motifs('q', 1, [2], 43)
		T = L.random_motifs('t', 2, [2, 3], 44)
		bg = L.symmetrical([0.05, 0.4, 0.5, 0.05])
		blocks, _ = self.column_scores(Q, T, 'q1', 'blic1', pseudo=0.1,
			extra=['-bfile', bgfile])
		expected, _ = L.column_scores(Q[0], T, 'blic1', bg, 0.1, False)
		self.assert_scores(blocks, expected, rel=2e-4)

	def test_background_defaults_to_the_query_file(self):
		"""Without -bfile the background is the one in the query file; the
		target file's background section is ignored."""
		Q = L.random_motifs('q', 1, [2], 45)
		T = L.random_motifs('t', 2, [2, 3], 46)
		qbg = [0.1, 0.4, 0.4, 0.1]
		blocks, _ = self.column_scores(Q, T, 'q1', 'allr', pseudo=0.1,
			qkw={'bg': qbg}, tkw={'bg': [0.4, 0.1, 0.1, 0.4]})
		expected, _ = L.column_scores(Q[0], T, 'allr', L.symmetrical(qbg), 0.1, False)
		self.assert_scores(blocks, expected, rel=2e-4)

	def test_allr_discards_motifs_with_zero_probabilities(self):
		"""With -dist allr and no pseudocount a motif containing a zero is
		dropped (log of zero); the other motif is kept."""
		q = self.meme('q.meme', [motif('good', [[0.4, 0.2, 0.2, 0.2]])])
		t = self.meme('t.meme', [motif('zero', [[1.0, 0.0, 0.0, 0.0]]),
			motif('t2', [[0.4, 0.2, 0.2, 0.2]])])
		res = self.run_tt(['-text', '-dist', 'allr', '-motif-pseudo', '0', '-thresh', '5',
			'-evalue', q, t])
		self.assertEqual(res.returncode, 0, res.stderr)
		self.assertIn("Discarding motif 'zero'", res.stderr)
		_, rows, _ = L.parse_tsv(res.stdout)
		self.assertEqual([r[1] for r in rows], ['t2'])

	def test_ed_keeps_motifs_with_zero_probabilities(self):
		q = self.meme('q.meme', [motif('good', [[0.4, 0.2, 0.2, 0.2]])])
		t = self.meme('t.meme', [motif('zero', [[1.0, 0.0, 0.0, 0.0]]),
			motif('t2', [[0.4, 0.2, 0.2, 0.2]])])
		res = self.run_tt(['-text', '-dist', 'ed', '-motif-pseudo', '0', '-thresh', '5',
			'-evalue', q, t])
		self.assertEqual(res.returncode, 0, res.stderr)
		_, rows, _ = L.parse_tsv(res.stdout)
		self.assertEqual(sorted(r[1] for r in rows), ['t2', 'zero'])

	def test_column_scores_file_holds_the_last_query(self):
		"""One file is written per run and each query overwrites it, so after
		two queries it has the second query's column count."""
		Q = [motif('q1', [[0.7, 0.1, 0.1, 0.1]]),
			motif('q2', [[0.7, 0.1, 0.1, 0.1], [0.1, 0.7, 0.1, 0.1]])]
		T = [motif('t', [[0.1, 0.1, 0.1, 0.7]])]
		q = self.meme('q.meme', Q)
		t = self.meme('t.meme', T)
		cs = self.path('cs.txt')
		res = self.run_tt(['-text', '-norc', '-column-scores', cs, q, t])
		self.assertEqual(res.returncode, 0, res.stderr)
		with open(cs) as f:
			blocks = L.parse_column_scores(f.read())
		self.assertEqual(len(blocks), 1)
		self.assertEqual(len(blocks[0]), 2)

	def test_column_scores_unwritable_path_fails(self):
		q = self.meme('q.meme', [motif('q', [[0.7, 0.1, 0.1, 0.1]])])
		t = self.meme('t.meme', [motif('t', [[0.1, 0.1, 0.1, 0.7]])])
		res = self.run_tt(['-text', '-column-scores', self.path('nodir', 'cs.txt'), q, t])
		self.assertNotEqual(res.returncode, 0)


if __name__ == '__main__':
	unittest.main()
