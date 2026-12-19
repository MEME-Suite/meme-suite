"""Alignments, p-values, E-values and q-values of tomtom.

The expected rows come from the reference implementation in tomtom_testlib,
which computes every probability by enumerating the column choices and every
alignment by brute force, and from hand-worked small cases.
"""

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tomtom_testlib as L

ALL_DISTS = ['allr', 'ed', 'kullback', 'pearson', 'sandelin', 'blic1', 'blic5', 'llr1', 'llr5']

PEAKED = {
	'A': [0.94, 0.02, 0.02, 0.02], 'C': [0.02, 0.94, 0.02, 0.02],
	'G': [0.02, 0.02, 0.94, 0.02], 'T': [0.02, 0.02, 0.02, 0.94],
}


def peaked(word, ident, nsites=20):
	return {'id': ident, 'rows': [list(PEAKED[c]) for c in word], 'nsites': nsites}


class SearchCase(L.TomtomCase):

	def search(self, Q, T, args=(), qkw=None, tkw=None):
		q = self.meme('q.meme', Q, **(qkw or {}))
		t = self.meme('t.meme', T, **(tkw or {}))
		res = self.run_tt(['-text'] + list(args) + [q, t])
		self.assertEqual(res.returncode, 0, res.stderr)
		header, rows, comments = L.parse_tsv(res.stdout)
		self.assertEqual(header, L.TSV_HEADER)
		return rows, res

	def by_query(self, rows):
		out = {}
		for r in rows:
			out.setdefault(r[0], {})[r[1]] = r
		return out

	def assert_rows_match(self, rows, Q, T, **refkw):
		"""ROWS (from tomtom) equal the reference rows for every query."""
		got = self.by_query(rows)
		thresh = refkw.pop('thresh', 5)
		use_e = refkw.pop('use_evalue', True)
		for q in Q:
			ref = L.reference_rows(q, T, thresh=thresh, use_evalue=use_e, **refkw)
			have = got.get(q['id'], {})
			self.assertEqual(sorted(have), sorted(m['target'] for m in ref),
				'targets reported for %s' % q['id'])
			for m in ref:
				g = have[m['target']]
				ctx = '%s vs %s' % (q['id'], m['target'])
				self.assertEqual(int(g[2]), m['offset'], 'offset ' + ctx)
				self.assertEqual(int(g[6]), m['overlap'], 'overlap ' + ctx)
				self.assertEqual(g[9], m['strand'], 'orientation ' + ctx)
				self.assertTrue(L.close(float(g[3]), m['p']), 'p-value %s: %s != %r' % (ctx, g[3], m['p']))
				self.assertTrue(L.close(float(g[4]), m['e']), 'E-value %s: %s != %r' % (ctx, g[4], m['e']))
				self.assertTrue(L.close(float(g[5]), m['q']), 'q-value %s: %s != %r' % (ctx, g[5], m['q']))
				cq = L.consensus(L.pseudo_apply(q['rows'], q.get('nsites', 20), 0.1, [0.25] * 4))
				self.assertEqual(g[7], cq, 'query consensus ' + ctx)
				self.assertEqual(g[8], L.consensus(m['rows']), 'target consensus ' + ctx)


class AgainstReference(SearchCase):
	"""All distance functions, both scoring modes, with and without strands."""


def _reference_test(dist, complete, rc):
	def test(self):
		Q, T = L.dataset(dist, complete, rc)
		args = ['-dist', dist, '-thresh', '5', '-evalue']
		if not rc:
			args.append('-norc')
		if not complete:
			args.append('-incomplete-scores')
		rows, _ = self.search(Q, T, args)
		self.assertGreater(len(rows), 0)
		self.assert_rows_match(rows, Q, T, dist=dist, complete=complete, rc=rc)
	test.__doc__ = ('-dist %s with %s scores and %s: offset, overlap, strand, p-, '
		'E- and q-value and both consensus strings equal the reference for two '
		'queries against five targets.' % (
			dist, 'complete' if complete else 'incomplete',
			'both strands' if rc else '-norc'))
	return test


for _d in ALL_DISTS:
	for _c in (True, False):
		for _r in (True, False):
			setattr(AgainstReference, 'test_%s_%s_%s' % (
				_d, 'complete' if _c else 'incomplete', 'rc' if _r else 'norc'),
				_reference_test(_d, _c, _r))


class ReferenceVariations(SearchCase):

	def test_more_queries_and_wider_motifs_ed_complete(self):
		Q = L.random_motifs('q', 3, [1, 4, 3], 71)
		T = L.random_motifs('t', 6, [2, 5, 3], 72)
		rows, _ = self.search(Q, T, ['-thresh', '6', '-evalue'])
		self.assert_rows_match(rows, Q, T, thresh=6, dist='ed')

	def test_more_queries_and_wider_motifs_allr_incomplete(self):
		Q, T = L.dataset('allr', False, True, nq=3, nt=6, qw=(1, 4, 3), tw=(2, 5, 3), first_seed=73)
		rows, _ = self.search(Q, T, ['-thresh', '6', '-evalue', '-dist', 'allr', '-incomplete-scores'])
		self.assert_rows_match(rows, Q, T, thresh=6, dist='allr', complete=False)

	def test_pseudocount_option_reaches_the_search(self):
		Q = L.random_motifs('q', 2, [2, 3], 75)
		T = L.random_motifs('t', 4, [2, 3, 4], 76)
		rows, _ = self.search(Q, T, ['-thresh', '4', '-evalue', '-motif-pseudo', '2'])
		got = self.by_query(rows)
		self.assertTrue(got)
		self.assert_rows_match(rows, Q, T, thresh=4, dist='ed', pseudo=2.0)

	def test_q_value_threshold_is_the_default(self):
		"""Without -evalue, matches with q-value <= 0.5 (the default) print."""
		Q, T = L.dataset('ed', True, True)
		rows, _ = self.search(Q, T, [])
		self.assert_rows_match(rows, Q, T, thresh=0.5, use_evalue=False, dist='ed')
		self.assertTrue(all(float(r[5]) <= 0.5 for r in rows))

	def test_q_threshold_filters_rows(self):
		Q, T = L.dataset('ed', True, True)
		loose, _ = self.search(Q, T, ['-thresh', '0.9'])
		tight, _ = self.search(Q, T, ['-thresh', '0.2'])
		self.assertLess(len(tight), len(loose))
		self.assertTrue(all(float(r[5]) <= 0.2 for r in tight))
		self.assert_rows_match(tight, Q, T, thresh=0.2, use_evalue=False, dist='ed')

	def test_evalue_threshold_filters_rows(self):
		Q, T = L.dataset('ed', True, True)
		rows, _ = self.search(Q, T, ['-evalue', '-thresh', '0.5'])
		self.assertTrue(all(float(r[4]) <= 0.5 for r in rows))
		self.assert_rows_match(rows, Q, T, thresh=0.5, use_evalue=True, dist='ed')

	def test_rows_of_a_query_have_nondecreasing_p_values(self):
		Q, T = L.dataset('blic1', True, True)
		rows, _ = self.search(Q, T, ['-dist', 'blic1', '-thresh', '5', '-evalue'])
		for qid, d in self.by_query(rows).items():
			ps = [float(r[3]) for r in rows if r[0] == qid]
			self.assertEqual(ps, sorted(ps))

	def test_equal_p_values_are_ordered_by_larger_overlap(self):
		"""Among matches with equal p-values the larger overlap prints first.
		This seeded set (found by scanning with the reference) has targets of
		equal p-value and different overlap."""
		Q = L.random_motifs('q', 1, [3], 15)
		T = L.random_motifs('t', 12, [3, 2], 15 + 7000)
		for targets in (T, list(reversed(T))):
			rows, _ = self.search(Q, targets, ['-norc', '-thresh', '12', '-evalue'])
			keys = [(float(r[3]), -int(r[6])) for r in rows]
			self.assertEqual(keys, sorted(keys))
			by = {}
			for r in rows:
				by.setdefault(float(r[3]), set()).add(int(r[6]))
			self.assertTrue(any(len(v) > 1 for v in by.values()), 'the data should hold such a tie')

	def test_queries_print_in_file_order(self):
		Q = L.random_motifs('q', 3, [2, 3], 77)
		T = L.random_motifs('t', 4, [2, 3, 4], 78)
		rows, _ = self.search(Q, T, ['-thresh', '4', '-evalue'])
		order = []
		for r in rows:
			if r[0] not in order:
				order.append(r[0])
		self.assertEqual(order, [q['id'] for q in Q if q['id'] in order])


class HandWorkedCases(SearchCase):
	"""One query column against two one-column targets, so the pool has two
	columns and every probability is 1/2 or 1."""

	Q = [{'id': 'q', 'rows': [[0.7, 0.1, 0.1, 0.1]], 'nsites': 20}]
	T = [{'id': 'same', 'rows': [[0.7, 0.1, 0.1, 0.1]], 'nsites': 20},
		{'id': 'other', 'rows': [[0.1, 0.1, 0.1, 0.7]], 'nsites': 20}]

	def run_case(self, extra):
		rows, _ = self.search(self.Q, self.T, ['-norc', '-motif-pseudo', '0', '-thresh', '5',
			'-evalue'] + extra)
		return {r[1]: r for r in rows}

	def test_incomplete_scores_p_value_is_the_rank_in_the_pool(self):
		"""The better column is at least as good as 1 of 2 pool columns (p = 1/2),
		the worse as 2 of 2 (p = 1); E = p * 2 targets; BH over two p-values
		gives q = min(.5 * 2 / 1, 1 * 2 / 2) = 1 for both."""
		rows = self.run_case(['-incomplete-scores'])
		self.assertEqual(float(rows['same'][3]), 0.5)
		self.assertEqual(float(rows['same'][4]), 1.0)
		self.assertEqual(float(rows['same'][5]), 1.0)
		self.assertEqual(float(rows['other'][3]), 1.0)
		self.assertEqual(float(rows['other'][4]), 2.0)
		self.assertEqual(float(rows['other'][5]), 1.0)

	def test_complete_scores_agree_for_one_column(self):
		"""After shifting the median column to zero (the lower of two values)
		the better column still beats half the pool and the other none."""
		rows = self.run_case([])
		self.assertEqual(float(rows['same'][3]), 0.5)
		self.assertEqual(float(rows['other'][3]), 1.0)

	def test_evalue_threshold_equal_to_an_e_value_keeps_the_row(self):
		"""'same' has E-value exactly 1 (p = 1/2, two targets); -thresh 1 keeps
		it and drops 'other' (E = 2)."""
		rows = self.run_case(['-incomplete-scores', '-evalue', '-thresh', '1'])
		self.assertEqual(sorted(rows), ['same'])

	def test_q_threshold_equal_to_a_q_value_keeps_the_row(self):
		"""Both q-values are exactly 1, and -thresh 1 keeps both rows."""
		rows, _ = self.search(self.Q, self.T, ['-norc', '-motif-pseudo', '0',
			'-incomplete-scores', '-thresh', '1'])
		self.assertEqual(sorted(r[1] for r in rows), ['other', 'same'])

	def test_consensus_of_a_uniform_column_is_the_first_letter(self):
		"""The consensus letter of a column is the first one with the highest
		probability (compared as single-precision numbers), so a uniform column
		reads A."""
		Q = [{'id': 'q', 'rows': [[0.25, 0.25, 0.25, 0.25], [0.1, 0.1, 0.1, 0.7], [0.25, 0.25, 0.25, 0.25]], 'nsites': 20}]
		T = [{'id': 't', 'rows': [[0.25, 0.25, 0.25, 0.25]] * 3, 'nsites': 20}, peaked('ACG', 'x')]
		rows, _ = self.search(Q, T, ['-norc', '-thresh', '5', '-evalue'])
		self.assertEqual({r[7] for r in rows}, {'ATA'})
		self.assertEqual({r[8] for r in rows if r[1] == 't'}, {'AAA'})

	def test_offset_and_overlap_of_single_columns(self):
		rows = self.run_case([])
		self.assertEqual(rows['same'][2], '0')
		self.assertEqual(rows['same'][6], '1')
		self.assertEqual(rows['same'][9], '+')

	def test_q_values_with_one_strand_pool_of_four(self):
		"""Four targets, one column each, norc, incomplete scores.  The query
		equals target t1; the other columns are ranked by distance.  Each p is
		the fraction of the pool at least as close, so the p-values are 1/4,
		2/4, 3/4 and 1, E = 4p and BH q-values min over larger ranks of
		p * 4 / rank: all equal 1."""
		cols = [[0.7, 0.1, 0.1, 0.1], [0.5, 0.3, 0.1, 0.1], [0.3, 0.3, 0.3, 0.1],
			[0.1, 0.1, 0.1, 0.7]]
		T = [{'id': 't%d' % (i + 1), 'rows': [c], 'nsites': 20} for i, c in enumerate(cols)]
		rows, _ = self.search(self.Q, T, ['-norc', '-motif-pseudo', '0', '-incomplete-scores',
			'-thresh', '9', '-evalue'])
		ps = sorted(float(r[3]) for r in rows)
		self.assertEqual(ps, [0.25, 0.5, 0.75, 1.0])
		by = {r[1]: r for r in rows}
		self.assertEqual(float(by['t1'][3]), 0.25)
		self.assertEqual(float(by['t1'][4]), 1.0)
		self.assertEqual(float(by['t1'][5]), 1.0)
		for tid, p in (('t2', 0.5), ('t3', 0.75), ('t4', 1.0)):
			self.assertEqual(float(by[tid][3]), p)
			self.assertEqual(float(by[tid][5]), 1.0)


class Alignment(SearchCase):
	"""Offsets, overlaps and strands of embedded and reverse complemented
	motifs, from the definition of the offset (the number of target columns
	before the first aligned query column; negative when the query has the
	extra columns)."""

	def best(self, dist, Q, T, extra=()):
		rows, _ = self.search(Q, T, ['-dist', dist, '-thresh', '5', '-evalue'] + list(extra))
		return {r[1]: r for r in rows}

	def test_query_inside_target_has_positive_offset(self):
		for dist in ALL_DISTS:
			Q = [peaked('GATC', 'q')]
			T = [peaked('TTGATCAA', 't'), peaked('CCCCCCCC', 'x')]
			r = self.best(dist, Q, T, ['-norc'])['t']
			self.assertEqual((r[2], r[6], r[9]), ('2', '4', '+'), dist)

	def test_target_inside_query_has_negative_offset(self):
		for dist in ALL_DISTS:
			Q = [peaked('TTGATCAA', 'q')]
			T = [peaked('GATC', 't'), peaked('CCCCCCCC', 'x')]
			r = self.best(dist, Q, T, ['-norc'])['t']
			self.assertEqual((r[2], r[6], r[9]), ('-2', '4', '+'), dist)

	def test_overhang_alignment_at_the_end(self):
		"""Query TTGA against target GATT: the query's last two columns (GA)
		are the target's first two, so the target starts two columns into the
		query: offset -2, overlap 2."""
		Q = [peaked('TTGA', 'q')]
		T = [peaked('GATT', 't'), peaked('CCCCGGGG', 'x')]
		r = self.best('ed', Q, T, ['-norc'])['t']
		self.assertEqual((r[2], r[6]), ('-2', '2'))

	def test_reverse_complement_target_reports_minus_strand(self):
		"""The target is T followed by GTCATC, the reverse complement of the
		query GATGAC, so the minus strand of the target reads GATGACA and the
		query aligns at offset 0 with overlap 6."""
		for dist in ALL_DISTS:
			Q = [peaked('GATGAC', 'q')]
			T = [peaked('TGTCATC', 't'), peaked('CCCCCCCC', 'x')]
			r = self.best(dist, Q, T)['t']
			self.assertEqual((r[2], r[6], r[9]), ('0', '6', '-'), dist)
			self.assertEqual(r[8], 'GATGACA', dist)

	def test_norc_does_not_find_the_reverse_complement(self):
		"""Without the minus strand the reverse complement is a poor match, so
		its p-value is larger."""
		Q = [peaked('GATGAC', 'q')]
		T = [peaked('GTCATC', 't'), peaked('CCCCCCCC', 'x')]
		both = self.best('ed', Q, T)
		norc = self.best('ed', Q, T, ['-norc'])
		self.assertEqual(both['t'][9], '-')
		self.assertLess(float(both['t'][3]), float(norc['t'][3]))

	def test_forward_beats_reverse_complement_for_a_forward_match(self):
		Q = [peaked('GATGAC', 'q')]
		T = [peaked('GATGAC', 't'), peaked('CCCCCCCC', 'x')]
		r = self.best('ed', Q, T)['t']
		self.assertEqual((r[2], r[6], r[9]), ('0', '6', '+'))

	def test_internal_requires_full_overlap_of_the_shorter_motif(self):
		"""With -internal the aligned region covers the whole shorter motif."""
		Q = [peaked('GATC', 'q')]
		T = [peaked('CCGATCCC', 't'), peaked('GATCAAAA', 'u'), peaked('AAAAGATC', 'v')]
		rows, _ = self.search(Q, T, ['-internal', '-norc', '-thresh', '5', '-evalue'])
		for r in rows:
			self.assertEqual(r[6], '4', r)
		got = {r[1]: r for r in rows}
		self.assertEqual(got['t'][2], '2')
		self.assertEqual(got['u'][2], '0')
		self.assertEqual(got['v'][2], '4')

	def test_without_internal_overhangs_are_allowed(self):
		"""The same query aligned to a target that only shares two columns
		reports a partial overlap when -internal is not given."""
		Q = [peaked('GATC', 'q')]
		T = [peaked('TCAAAAAA', 't'), peaked('ACGTACGT', 'x')]
		rows, _ = self.search(Q, T, ['-norc', '-thresh', '5', '-evalue'])
		got = {r[1]: r for r in rows}
		self.assertEqual((got['t'][2], got['t'][6]), ('-2', '2'))

	def test_min_overlap_excludes_short_alignments(self):
		"""TCAAAAAA shares only two columns with GATC; with -min-overlap 3 the
		best alignment must overlap at least three columns, so it moves."""
		Q = [peaked('GATC', 'q')]
		T = [peaked('TCAAAAAA', 't'), peaked('ACGTACGT', 'x')]
		rows, _ = self.search(Q, T, ['-norc', '-min-overlap', '3', '-thresh', '5', '-evalue'])
		got = {r[1]: r for r in rows}
		self.assertGreaterEqual(int(got['t'][6]), 3)

	def test_min_overlap_larger_than_a_motif_is_reduced(self):
		"""A minimum overlap above the width of either motif falls back to the
		width of the shorter one, so the alignment is the full overlap."""
		Q = [peaked('GA', 'q')]
		T = [peaked('GA', 't'), peaked('CC', 'x')]
		rows, _ = self.search(Q, T, ['-norc', '-min-overlap', '7', '-thresh', '5', '-evalue'])
		got = {r[1]: r for r in rows}
		self.assertEqual((got['t'][2], got['t'][6]), ('0', '2'))

	def test_internal_and_min_overlap_incomplete_against_reference(self):
		for rc in (False, True):
			for kw, args in ((dict(internal=True), ['-internal']),
					(dict(min_overlap=2), ['-min-overlap', '2'])):
				Q, T = L.dataset('ed', False, rc, qw=(3, 2), tw=(2, 4, 3, 5), **kw)
				a = ['-incomplete-scores', '-thresh', '5', '-evalue'] + args + ([] if rc else ['-norc'])
				rows, _ = self.search(Q, T, a)
				self.assert_rows_match(rows, Q, T, complete=False, rc=rc, **kw)

	def test_internal_and_min_overlap_complete_offsets_against_reference(self):
		"""In complete mode only the chosen alignment is compared: offset,
		overlap and strand of every row equal the reference."""
		for rc in (False, True):
			Q, T = L.dataset('ed', True, rc, qw=(3, 2), tw=(2, 4, 3, 5))
			for kw, args in ((dict(internal=True), ['-internal']),
					(dict(min_overlap=2), ['-min-overlap', '2'])):
				a = ['-thresh', '5', '-evalue'] + args + ([] if rc else ['-norc'])
				rows, _ = self.search(Q, T, a)
				got = self.by_query(rows)
				for q in Q:
					ref = {(m['target']): m for m in L.reference_matches(
						q, T, complete=True, rc=rc, **kw)}
					for tid, g in got[q['id']].items():
						cands = [m for m in L.reference_matches(q, T, complete=True, rc=rc, **kw)
							if m['target'] == tid and m['strand'] == g[9]]
						self.assertEqual((int(g[2]), int(g[6])),
							(cands[0]['offset'], cands[0]['overlap']), '%s %s' % (q['id'], tid))


class Databases(SearchCase):

	def test_two_target_files_equal_one_concatenated_file(self):
		"""Targets of several files form one pool, so the rows equal those from
		one file holding the same motifs."""
		Q = L.random_motifs('q', 2, [2, 3], 81)
		T1 = L.random_motifs('a', 3, [2, 3], 82)
		T2 = L.random_motifs('b', 3, [4, 2], 83)
		q = self.meme('q.meme', Q)
		t1 = self.meme('t1.meme', T1)
		t2 = self.meme('t2.meme', T2)
		res = self.run_tt(['-text', '-thresh', '6', '-evalue', q, t1, t2])
		self.assertEqual(res.returncode, 0, res.stderr)
		_, rows, _ = L.parse_tsv(res.stdout)
		self.assert_rows_match(rows, Q, T1 + T2, thresh=6, dist='ed')

	def test_only_the_first_file_is_the_query_database(self):
		"""A third file is a target database, not another query set."""
		Q1 = L.random_motifs('q', 1, [3], 84)
		Q2 = L.random_motifs('r', 1, [3], 85)
		T = L.random_motifs('t', 3, [2, 3], 86)
		q1 = self.meme('q1.meme', Q1)
		q2 = self.meme('q2.meme', Q2)
		t = self.meme('t.meme', T)
		res = self.run_tt(['-text', '-thresh', '6', '-evalue', q1, q2, t])
		self.assertEqual(res.returncode, 0, res.stderr)
		_, rows, _ = L.parse_tsv(res.stdout)
		self.assertEqual({r[0] for r in rows}, {'q1'})
		self.assert_rows_match(rows, Q1, Q2 + T, thresh=6, dist='ed')

	def test_motif_name_in_two_target_files_matches_in_both(self):
		"""The same target id in two databases is two targets."""
		Q = L.random_motifs('q', 1, [3], 87)
		T = L.random_motifs('t', 2, [2, 3], 88)
		q = self.meme('q.meme', Q)
		t1 = self.meme('t1.meme', T)
		t2 = self.meme('t2.meme', T)
		res = self.run_tt(['-text', '-thresh', '8', '-evalue', q, t1, t2])
		self.assertEqual(res.returncode, 0, res.stderr)
		_, rows, _ = L.parse_tsv(res.stdout)
		self.assertEqual(sorted(r[1] for r in rows), ['t1', 't1', 't2', 't2'])

	def test_identical_databases_tie_in_database_order(self):
		"""The same targets in three files have equal p-values, so ties are
		broken by database order: in the XML, the targets of each tie group
		have increasing indices (database 0 first)."""
		import xml.etree.ElementTree as ET
		Q = L.random_motifs('q', 1, [3], 120)
		T = L.random_motifs('t', 2, [2, 3], 121)
		q = self.meme('q.meme', Q)
		files = [self.meme('t%d.meme' % i, T) for i in range(3)]
		out = self.path('tie')
		res = self.run_tt(['-oc', out, '-thresh', '10', '-evalue', q] + files)
		self.assertEqual(res.returncode, 0, res.stderr)
		root = ET.fromstring(res.read('tomtom.xml').encode('utf-8'))
		targets = root.find('matches').find('query').findall('target')
		self.assertEqual(len(targets), 6)
		groups = {}
		for t in targets:
			groups.setdefault(t.get('pv'), []).append(int(t.get('idx')))
		self.assertEqual(len(groups), 2)
		for idxs in groups.values():
			self.assertEqual(len(idxs), 3)
			self.assertEqual(idxs, sorted(idxs))

	def test_target_database_without_loadable_motifs_is_an_error(self):
		"""With -dist allr and no pseudocount every motif that has a zero is
		dropped; a target file that has only such motifs leaves nothing to search."""
		Q = [{'id': 'q', 'rows': [[0.4, 0.2, 0.2, 0.2]], 'nsites': 20}]
		T = [{'id': 'z', 'rows': [[1.0, 0.0, 0.0, 0.0]], 'nsites': 20},
			{'id': 'z2', 'rows': [[0.0, 1.0, 0.0, 0.0]], 'nsites': 20}]
		q = self.meme('q.meme', Q)
		t = self.meme('t.meme', T)
		res = self.run_tt(['-text', '-dist', 'allr', '-motif-pseudo', '0', q, t])
		self.assertEqual(res.returncode, 1)
		self.assertIn('No loadable (valid and non-excluded) motifs were found', res.stderr)

	def test_query_selection_by_id_matches_the_full_run(self):
		"""Queries are scored independently, so -m q2 gives q2's rows of the
		full run."""
		Q = L.random_motifs('q', 3, [2, 3], 89)
		T = L.random_motifs('t', 4, [2, 3, 4], 90)
		full, _ = self.search(Q, T, ['-thresh', '4', '-evalue'])
		sel, _ = self.search(Q, T, ['-thresh', '4', '-evalue', '-m', 'q2'])
		self.assertEqual(sel, [r for r in full if r[0] == 'q2'])
		self.assertTrue(sel)

	def test_query_selection_by_index_and_id_together(self):
		Q = L.random_motifs('q', 3, [2, 3], 91)
		T = L.random_motifs('t', 4, [2, 3, 4], 92)
		full, _ = self.search(Q, T, ['-thresh', '4', '-evalue'])
		sel, _ = self.search(Q, T, ['-thresh', '4', '-evalue', '-mi', '3', '-m', 'q1'])
		self.assertEqual({r[0] for r in sel}, {'q1', 'q3'})
		self.assertEqual(sel, [r for r in full if r[0] in ('q1', 'q3')])

	def test_mi_can_be_repeated(self):
		Q = L.random_motifs('q', 3, [2, 3], 93)
		T = L.random_motifs('t', 4, [2, 3, 4], 94)
		sel, _ = self.search(Q, T, ['-thresh', '4', '-evalue', '-mi', '1', '-mi', '2'])
		self.assertEqual({r[0] for r in sel}, {'q1', 'q2'})

	def test_wide_query_is_skipped_with_a_warning(self):
		"""Queries wider than 100 columns are skipped (memory is cubic in width)."""
		Q = L.random_motifs('q', 2, [3, 101], 95)
		T = L.random_motifs('t', 3, [2, 3], 96)
		rows, res = self.search(Q, T, ['-thresh', '4', '-evalue'])
		self.assertIn('skipping motif', res.stderr)
		self.assertIn('too wide (101 > 100)', res.stderr)
		self.assertEqual({r[0] for r in rows}, {'q1'})

	def test_only_wide_queries_is_an_error(self):
		Q = L.random_motifs('q', 1, [101], 97)
		T = L.random_motifs('t', 3, [2, 3], 98)
		q = self.meme('q.meme', Q)
		t = self.meme('t.meme', T)
		res = self.run_tt(['-text', q, t])
		self.assertEqual(res.returncode, 1)
		self.assertIn('The query motif you specified was not valid', res.stderr)

	def test_wide_target_is_not_skipped(self):
		"""Targets of any width are used."""
		Q = [peaked('GATC', 'q')]
		T = [dict(L.random_motifs('t', 1, [120], 99)[0]), peaked('GATC', 'same')]
		rows, _ = self.search(Q, T, ['-norc', '-thresh', '5', '-evalue', '-motif-pseudo', '0.1'])
		self.assertIn('same', {r[1] for r in rows})

	def test_small_target_database_warns(self):
		Q = L.random_motifs('q', 1, [3], 100)
		T = L.random_motifs('t', 3, [2, 3], 101)
		_, res = self.search(Q, T, ['-thresh', '4', '-evalue'])
		self.assertIn('Target database size too small (3)', res.stderr)

	def test_fifty_targets_do_not_warn(self):
		Q = L.random_motifs('q', 1, [3], 102)
		T = L.random_motifs('t', 50, [2, 3], 103)
		_, res = self.search(Q, T, ['-norc'])
		self.assertNotIn('too small', res.stderr)

	def test_more_than_100_matches_estimate_pi_zero(self):
		"""With more than 100 p-values (60 targets and their reverse
		complements) the q-values use an estimated pi_0 <= 1, so they stay
		between 0 and the Benjamini-Hochberg value and do not decrease with p."""
		Q = L.random_motifs('q', 1, [3], 104)
		T = L.random_motifs('t', 60, [2, 3, 4, 5], 105)
		rows, res = self.search(Q, T, ['-thresh', '60', '-evalue'])
		self.assertIn('Estimating pi_0 from all 120 observed p-values', res.stderr)
		ref = {m['target']: m for m in reversed(L.reference_matches(Q[0], T))}
		last = 0.0
		for r in rows:
			q = float(r[5])
			self.assertTrue(0.0 <= q <= 1.0)
			self.assertLessEqual(q, ref[r[1]]['q'] * (1 + 1e-4) + 1e-9, r[1])
			self.assertGreaterEqual(q, last - 1e-9)
			last = q


class SelfAndSymmetry(SearchCase):

	def test_every_motif_matches_itself_best(self):
		"""Searching a database against itself puts each motif first among
		its own matches: offset 0, full overlap, forward strand."""
		for dist in ALL_DISTS:
			M = L.random_motifs('m', 5, [3, 4, 5, 3, 4], 111)
			rows, _ = self.search(M, M, ['-dist', dist, '-thresh', '5', '-evalue'])
			first = {}
			for r in rows:
				first.setdefault(r[0], r)
			for m in M:
				r = first[m['id']]
				self.assertEqual((r[1], r[2], r[6], r[9]),
					(m['id'], '0', str(len(m['rows'])), '+'), '%s %s' % (dist, m['id']))

	def test_reverse_complemented_database_matches_with_minus_strand(self):
		"""A database of reverse complements of the queries matches each query
		on the minus strand at offset 0."""
		M = L.random_motifs('m', 4, [3, 4, 5, 3], 112)
		R = [{'id': 'r' + m['id'], 'rows': L.reverse_complement(m['rows']),
			'nsites': m['nsites']} for m in M]
		rows, _ = self.search(M, R, ['-thresh', '5', '-evalue'])
		first = {}
		for r in rows:
			first.setdefault(r[0], r)
		for m in M:
			r = first[m['id']]
			self.assertEqual((r[1], r[2], r[6], r[9]),
				('r' + m['id'], '0', str(len(m['rows'])), '-'))


if __name__ == '__main__':
	unittest.main()
