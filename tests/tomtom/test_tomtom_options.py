"""Every tomtom command-line option: accepted values, rejected values and the
effect on the output."""

import os
import shutil
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tomtom_testlib as L

OPTIONS = ['o', 'oc', 'xalph', 'bfile', 'motif-pseudo', 'm', 'mi', 'thresh',
	'evalue', 'dist', 'internal', 'min-overlap', 'norc', 'incomplete-scores',
	'text', 'png', 'eps', 'no-ssc', 'time', 'verbosity', 'version']


class OptionCase(L.TomtomCase):

	def setUp(self):
		super(OptionCase, self).setUp()
		self.Q = L.random_motifs('q', 2, [3, 2], 201)
		self.T = L.random_motifs('t', 4, [2, 3, 4], 202)
		self.q = self.meme('q.meme', self.Q)
		self.t = self.meme('t.meme', self.T)

	def run_text(self, *args):
		res = self.run_tt(['-text'] + list(args) + [self.q, self.t])
		return res

	def rows(self, res):
		return L.parse_tsv(res.stdout)[1]


class Usage(OptionCase):

	def test_no_arguments_prints_usage_and_exits_1(self):
		res = L.run_tomtom([], cwd=self.tmp)
		self.assertEqual(res.returncode, 1)
		self.assertIn('Usage:', res.stderr)
		self.assertIn('tomtom [options] <query file> <target file>+', res.stderr)
		self.assertIn('No query motif database supplied', res.stderr)

	def test_usage_documents_every_option(self):
		res = L.run_tomtom([], cwd=self.tmp)
		for opt in OPTIONS:
			self.assertIn('-' + opt, res.stderr, opt)

	def test_usage_lists_every_distance(self):
		"""The usage names the distances the parser accepts."""
		res = L.run_tomtom([], cwd=self.tmp)
		for d in ('allr', 'ed', 'kullback', 'pearson', 'sandelin', 'blic1', 'blic5', 'llr1', 'llr5'):
			self.assertIn(d, res.stderr)

	def test_missing_target_database(self):
		res = L.run_tomtom([self.q], cwd=self.tmp)
		self.assertEqual(res.returncode, 1)
		self.assertIn('No target motif database supplied', res.stderr)

	def test_unknown_option(self):
		res = L.run_tomtom(['-bogus', self.q, self.t], cwd=self.tmp)
		self.assertEqual(res.returncode, 1)
		self.assertIn('unrecognized option', res.stderr)
		self.assertIn('Usage:', res.stderr)

	def test_version(self):
		res = L.run_tomtom(['-version'], cwd=self.tmp)
		self.assertEqual(res.returncode, 0)
		self.assertRegex(res.stdout.strip(), r'^\d+\.\d+\.\d+$')
		self.assertEqual(res.stderr, '')


def _error_case(name, args, message):
	def test(self):
		res = L.run_tomtom(list(args) + [self.q, self.t], cwd=self.tmp)
		self.assertEqual(res.returncode, 1, res.stderr)
		self.assertIn(message, res.stderr)
	test.__doc__ = 'tomtom %s exits 1 with "%s".' % (' '.join(args), message)
	setattr(Usage, 'test_error_' + name, test)


for _n, _a, _m in [
		('thresh_not_a_number', ['-thresh', 'abc'], 'Option -thresh "abc" was not a number'),
		('thresh_negative', ['-thresh', '-1'], 'Option -thresh "-1" cannot be negative'),
		('thresh_above_one_needs_evalue', ['-thresh', '2'], 'Option -thresh (2) must be less than 1 unless -evalue is specified'),
		('mi_not_a_number', ['-mi', 'x'], 'Option -mi "x" was not a number'),
		('mi_zero', ['-mi', '0'], 'Option -mi "0" cannot be zero or negative'),
		('mi_negative', ['-mi', '-2'], 'Option -mi "-2" cannot be zero or negative'),
		('min_overlap_not_a_number', ['-min-overlap', 'x'], 'Option -min-overlap "x" was not a number'),
		('min_overlap_negative', ['-min-overlap', '-1'], 'Option -min-overlap "-1" cannot be negative'),
		('motif_pseudo_not_a_number', ['-motif-pseudo', 'x'], 'Option -motif-pseudo "x" was not a number'),
		('motif_pseudo_negative', ['-motif-pseudo', '-1'], 'Option -motif-pseudo "-1" cannot be negative'),
		('dist_unknown', ['-dist', 'foo'], 'Option -dist "foo" was not an allowed value'),
		('verbosity_not_a_number', ['-verbosity', 'x'], 'Option -verbosity "x" was not a number'),
		('verbosity_too_large', ['-verbosity', '9'], 'Option -verbosity "9" was not an allowed value'),
		('verbosity_zero', ['-verbosity', '0'], 'Option -verbosity "0" was not an allowed value'),
		('bfile_with_ed', ['-dist', 'ed', '-bfile', 'x'], "Option '-bfile' is not allowed with '-dist ed'"),
		('bfile_with_default_dist', ['-bfile', 'x'], "Option '-bfile' is not allowed with '-dist ed'"),
		('bfile_with_kullback', ['-dist', 'kullback', '-bfile', 'x'], "Option '-bfile' is not allowed with '-dist kullback'"),
		('bfile_with_pearson', ['-dist', 'pearson', '-bfile', 'x'], "Option '-bfile' is not allowed with '-dist pearson'"),
		('bfile_with_sandelin', ['-dist', 'sandelin', '-bfile', 'x'], "Option '-bfile' is not allowed with '-dist sandelin'"),
		('time_negative', ['-thresh', '0.5', '-time', '-3'], 'Option -time "-3" must be > 0'),
		]:
	_error_case(_n, _a, _m)


class OutputLocation(OptionCase):

	def test_oc_creates_the_directory_and_three_files(self):
		out = self.path('out1')
		res = self.run_tt(['-oc', out, self.q, self.t], outdir=None)
		self.assertEqual(res.returncode, 0, res.stderr)
		self.assertEqual(sorted(os.listdir(out)), ['tomtom.html', 'tomtom.tsv', 'tomtom.xml'])

	def test_o_creates_a_new_directory(self):
		out = self.path('out2')
		res = self.run_tt(['-o', out, self.q, self.t])
		self.assertEqual(res.returncode, 0, res.stderr)
		self.assertTrue(os.path.exists(os.path.join(out, 'tomtom.tsv')))

	def test_o_refuses_an_existing_directory(self):
		out = self.path('out3')
		os.mkdir(out)
		res = self.run_tt(['-o', out, self.q, self.t])
		self.assertEqual(res.returncode, 1)
		self.assertIn('Unable to create output directory', res.stderr)
		self.assertEqual(os.listdir(out), [])

	def test_oc_replaces_the_output_of_an_existing_directory(self):
		out = self.path('out4')
		res = self.run_tt(['-oc', out, self.q, self.t])
		first = L.read_text(os.path.join(out, 'tomtom.tsv')).split('\n')[0]
		with open(os.path.join(out, 'tomtom.tsv'), 'w') as f:
			f.write('stale\n')
		res = self.run_tt(['-oc', out, '-thresh', '0.9', self.q, self.t])
		self.assertEqual(res.returncode, 0, res.stderr)
		self.assertEqual(L.read_text(os.path.join(out, 'tomtom.tsv')).split('\n')[0], first)

	def test_default_directory_is_tomtom_out(self):
		"""Without -o, -oc or -text the output goes to ./tomtom_out."""
		res = run_in(self.tmp, [self.q, self.t])
		self.assertEqual(res.returncode, 0, res.stderr)
		self.assertTrue(os.path.exists(os.path.join(self.tmp, 'tomtom_out', 'tomtom.tsv')))

	def test_unwritable_parent_directory_fails(self):
		res = self.run_tt(['-oc', self.path('no', 'such', 'dir'), self.q, self.t])
		self.assertEqual(res.returncode, 1)
		self.assertIn('Unable to create output directory', res.stderr)

	def test_text_writes_tsv_to_stdout_and_no_files(self):
		res = self.run_text('-thresh', '0.9')
		self.assertEqual(res.returncode, 0, res.stderr)
		self.assertTrue(res.stdout.startswith('Query_ID\tTarget_ID'))
		self.assertEqual(os.listdir(self.tmp).count('tomtom_out'), 0)

	def test_text_overrides_oc(self):
		out = self.path('never')
		res = L.run_tomtom(['-text', '-oc', out, self.q, self.t], cwd=self.tmp)
		self.assertEqual(res.returncode, 0, res.stderr)
		self.assertFalse(os.path.exists(out))
		self.assertTrue(res.stdout.startswith('Query_ID'))

	def test_text_output_equals_the_tsv_file(self):
		a = self.run_text('-thresh', '0.9')
		out = self.path('o5')
		b = self.run_tt(['-oc', out, '-thresh', '0.9', self.q, self.t])
		ta = L.parse_tsv(a.stdout)
		tb = L.parse_tsv(L.read_text(os.path.join(out, 'tomtom.tsv')))
		self.assertEqual(ta[0], tb[0])
		self.assertEqual(ta[1], tb[1])


def run_in(cwd, args):
	return L.run_tomtom(args, cwd=cwd)


class Thresholds(OptionCase):

	def test_default_threshold_is_q_value_half(self):
		res = self.run_text()
		for r in self.rows(res):
			self.assertLessEqual(float(r[5]), 0.5)

	def test_thresh_zero_prints_no_rows(self):
		res = self.run_text('-thresh', '0')
		self.assertEqual(self.rows(res), [])

	def test_q_thresh_is_a_deprecated_alias_with_a_warning(self):
		a = self.run_text('-q-thresh', '0.3')
		b = self.run_text('-thresh', '0.3')
		self.assertEqual(self.rows(a), self.rows(b))
		self.assertIn('-q-thresh is deprecated', a.stderr)
		self.assertNotIn('deprecated', b.stderr)

	def test_evalue_flag_switches_the_threshold_to_e_values(self):
		a = self.rows(self.run_text('-evalue', '-thresh', '1'))
		self.assertGreater(len(a), 0)
		for r in a:
			self.assertLessEqual(float(r[4]), 1)
		# a q-value threshold of 1 prints every match, including those with E-value > 1
		b = self.rows(self.run_text('-thresh', '1'))
		self.assertGreater(len(b), len(a))
		self.assertTrue(any(float(r[4]) > 1 for r in b))

	def test_evalue_allows_thresholds_above_one(self):
		res = self.run_text('-evalue', '-thresh', '10')
		self.assertEqual(res.returncode, 0, res.stderr)
		self.assertGreater(len(self.rows(res)), 0)

	def test_q_threshold_of_one_is_allowed(self):
		res = self.run_text('-thresh', '1')
		self.assertEqual(res.returncode, 0, res.stderr)


class Distances(OptionCase):

	def test_every_distance_runs(self):
		for dist in ('allr', 'ed', 'kullback', 'pearson', 'sandelin', 'blic1', 'blic5', 'llr1', 'llr5'):
			res = self.run_text('-dist', dist, '-evalue', '-thresh', '10')
			self.assertEqual(res.returncode, 0, '%s: %s' % (dist, res.stderr))
			self.assertGreater(len(self.rows(res)), 0, dist)

	def test_default_distance_is_ed(self):
		a = self.run_text('-evalue', '-thresh', '10')
		b = self.run_text('-evalue', '-thresh', '10', '-dist', 'ed')
		self.assertEqual(self.rows(a), self.rows(b))

	def test_distances_give_different_p_values(self):
		seen = set()
		for dist in ('allr', 'ed', 'kullback', 'pearson', 'sandelin', 'blic1', 'blic5'):
			res = self.run_text('-dist', dist, '-evalue', '-thresh', '10')
			seen.add(tuple(r[3] for r in self.rows(res)))
		self.assertGreater(len(seen), 3)

	def test_blic_and_llr_need_dna_motifs(self):
		"""blic1, blic5, llr1 and llr5 set the query alphabet to DNA, so protein
		motifs are rejected."""
		prot = os.path.join(L.SRC_DIR, 'tests', 'common', 'lipo.meme.html')
		for dist in ('blic1', 'blic5', 'llr1', 'llr5'):
			res = L.run_tomtom(['-text', '-dist', dist, prot, prot], cwd=self.tmp)
			self.assertEqual(res.returncode, 1, dist)
			self.assertIn("uses a 'Protein' alphabet when a 'DNA' alphabet was expected", res.stderr)

	def test_protein_motifs_work_with_ed_and_have_no_strands(self):
		prot = os.path.join(L.SRC_DIR, 'tests', 'common', 'lipo.meme.html')
		res = L.run_tomtom(['-text', '-dist', 'pearson', '-thresh', '1', '-evalue', prot, prot], cwd=self.tmp)
		self.assertEqual(res.returncode, 0, res.stderr)
		rows = L.parse_tsv(res.stdout)[1]
		self.assertTrue(rows)
		self.assertEqual({r[9] for r in rows}, {'+'})


class BackgroundFile(OptionCase):

	def test_bfile_changes_allr_and_blic_scores(self):
		bg = self.write('bg.txt', 'A 0.1\nC 0.4\nG 0.4\nT 0.1\n')
		for dist in ('allr', 'blic1'):
			a = self.run_text('-dist', dist, '-evalue', '-thresh', '10')
			b = self.run_text('-dist', dist, '-evalue', '-thresh', '10', '-bfile', bg)
			self.assertNotEqual([r[3] for r in self.rows(a)], [r[3] for r in self.rows(b)], dist)

	def test_bfile_motif_file_and_motif_keywords_mean_the_query_background(self):
		"""-bfile motif-file and -bfile --motif-- are the same as no -bfile
		(the default background is the query file's)."""
		base = self.run_text('-dist', 'allr', '-evalue', '-thresh', '10')
		for word in ('motif-file', '--motif--'):
			res = self.run_text('-dist', 'allr', '-evalue', '-thresh', '10', '-bfile', word)
			self.assertEqual(res.returncode, 0, res.stderr)
			self.assertEqual(self.rows(res), self.rows(base), word)

	def test_missing_bfile_is_an_error(self):
		res = self.run_text('-dist', 'allr', '-bfile', self.path('nope.bg'))
		self.assertEqual(res.returncode, 1)

	def test_bfile_recorded_in_xml(self):
		bg = self.write('bg.txt', 'A 0.1\nC 0.4\nG 0.4\nT 0.1\n')
		res = self.run_tt(['-dist', 'allr', '-bfile', bg, self.q, self.t])
		self.assertEqual(res.returncode, 0, res.stderr)
		xml = res.read('tomtom.xml')
		self.assertIn('<background from="%s"' % bg, xml)
		self.assertIn('A="0.1"', xml)
		self.assertIn('C="0.4"', xml)


class StrandAndScoring(OptionCase):

	def test_norc_has_only_forward_strand_rows(self):
		res = self.run_text('-norc', '-evalue', '-thresh', '10')
		self.assertEqual({r[9] for r in self.rows(res)}, {'+'})

	def test_default_reports_minus_strand_rows(self):
		res = self.run_text('-evalue', '-thresh', '10')
		self.assertIn('-', {r[9] for r in self.rows(res)})

	def test_norc_changes_p_values(self):
		"""With one strand the column pool and the alignments tested are half as many."""
		a = self.run_text('-evalue', '-thresh', '10')
		b = self.run_text('-norc', '-evalue', '-thresh', '10')
		self.assertNotEqual([r[3] for r in self.rows(a)], [r[3] for r in self.rows(b)])

	def test_incomplete_scores_changes_p_values(self):
		a = self.run_text('-evalue', '-thresh', '10')
		b = self.run_text('-evalue', '-thresh', '10', '-incomplete-scores')
		self.assertNotEqual([r[3] for r in self.rows(a)], [r[3] for r in self.rows(b)])

	def test_minus_strand_target_consensus_is_reverse_complemented(self):
		Q = [{'id': 'q', 'rows': [[0.94, 0.02, 0.02, 0.02], [0.02, 0.02, 0.94, 0.02]], 'nsites': 20}]
		T = [{'id': 't', 'rows': [[0.02, 0.94, 0.02, 0.02], [0.02, 0.02, 0.02, 0.94]], 'nsites': 20},
			{'id': 'x', 'rows': [[0.02, 0.02, 0.94, 0.02]] * 3, 'nsites': 20}]
		q = self.meme('q1.meme', Q)
		t = self.meme('t1.meme', T)
		res = self.run_tt(['-text', '-evalue', '-thresh', '10', q, t])
		rows = {r[1]: r for r in L.parse_tsv(res.stdout)[1]}
		# the reverse complement of CT is AG, which is the query
		self.assertEqual((rows['t'][7], rows['t'][8], rows['t'][9]), ('AG', 'AG', '-'))


class MotifSelection(OptionCase):

	def test_m_selects_a_query_by_id(self):
		res = self.run_text('-m', 'q2', '-evalue', '-thresh', '10')
		self.assertEqual({r[0] for r in self.rows(res)}, {'q2'})

	def test_m_repeated_selects_several(self):
		res = self.run_text('-m', 'q1', '-m', 'q2', '-evalue', '-thresh', '10')
		self.assertEqual({r[0] for r in self.rows(res)}, {'q1', 'q2'})

	def test_mi_selects_by_one_based_index(self):
		res = self.run_text('-mi', '1', '-evalue', '-thresh', '10')
		self.assertEqual({r[0] for r in self.rows(res)}, {'q1'})

	def test_unknown_motif_id_is_an_error(self):
		res = self.run_text('-m', 'nosuch')
		self.assertEqual(res.returncode, 1)
		self.assertIn("Requested motif 'nosuch' was not found in file", res.stderr)

	def test_index_beyond_the_file_is_an_error(self):
		res = self.run_text('-mi', '9')
		self.assertEqual(res.returncode, 1)
		self.assertIn('Requested motif number', res.stderr)
		self.assertIn('was not found in file', res.stderr)

	def test_selection_applies_to_queries_not_targets(self):
		a = self.run_text('-m', 'q1', '-evalue', '-thresh', '10')
		self.assertEqual({r[1] for r in self.rows(a)}, {'t1', 't2', 't3', 't4'})


class PseudocountOption(OptionCase):

	def test_pseudocount_changes_results(self):
		a = self.run_text('-evalue', '-thresh', '10')
		b = self.run_text('-evalue', '-thresh', '10', '-motif-pseudo', '10')
		self.assertNotEqual([r[3] for r in self.rows(a)], [r[3] for r in self.rows(b)])

	def test_zero_pseudocount_is_accepted(self):
		res = self.run_text('-evalue', '-thresh', '10', '-motif-pseudo', '0')
		self.assertEqual(res.returncode, 0, res.stderr)

	def test_pseudocount_recorded_in_xml_motif_columns(self):
		"""The XML motif columns are the pseudocounted probabilities."""
		out = self.path('xo')
		res = self.run_tt(['-oc', out, '-evalue', '-thresh', '10', '-motif-pseudo', '5', self.q, self.t])
		xml = L.read_text(os.path.join(out, 'tomtom.xml'))
		first = self.Q[0]['rows'][0]
		want = (first[0] * 20 + 5 * 0.25) / 25.0
		self.assertIn('A="%g"' % want, xml)


class WarningsAndVerbosity(OptionCase):

	def test_verbosity_levels_control_messages(self):
		counts = {}
		for v in (1, 2, 3, 4, 5):
			res = self.run_text('-verbosity', str(v))
			self.assertEqual(res.returncode, 0, res.stderr)
			counts[v] = len(res.stderr.splitlines())
		self.assertEqual(counts[1], 0)
		self.assertGreater(counts[2], 0)

	def test_default_verbosity_reports_progress(self):
		res = self.run_text()
		self.assertIn('Processing query 1 out of 2', res.stderr)
		self.assertIn('Processing query 2 out of 2', res.stderr)

	def test_quiet_verbosity_has_no_progress(self):
		res = self.run_text('-verbosity', '1')
		self.assertNotIn('Processing query', res.stderr)

	def test_output_directory_message_at_normal_verbosity(self):
		out = self.path('vo')
		res = self.run_tt(['-oc', out, self.q, self.t])
		self.assertIn("Writing results to output directory '%s'" % out, res.stderr)

	def test_output_directory_message_silent_when_quiet(self):
		out = self.path('vq')
		res = self.run_tt(['-oc', out, '-verbosity', '1', self.q, self.t])
		self.assertNotIn('Writing results', res.stderr)


class TimeLimit(OptionCase):

	def test_tiny_time_limit_aborts(self):
		"""-time is a CPU-time budget in seconds; a budget far below the time to
		read the motifs ends the run with a failure status.  (-thresh comes first
		so that the option's number parsing has run once before it.)"""
		res = L.run_tomtom(['-text', '-thresh', '0.5', '-time', '1e-9', self.q, self.t], cwd=self.tmp)
		self.assertEqual(res.returncode, 1)
		self.assertIn('Tomtom exceeded the maximum allowed processing time', res.stderr)

	def test_generous_time_limit_runs_to_completion(self):
		res = L.run_tomtom(['-text', '-thresh', '0.5', '-time', '1000', self.q, self.t], cwd=self.tmp)
		self.assertEqual(res.returncode, 0, res.stderr)
		self.assertTrue(res.stdout.startswith('Query_ID'))


class Logos(OptionCase):

	def logo_run(self, *extra):
		out = self.path('logos')
		res = self.run_tt(['-oc', out, '-evalue', '-thresh', '10'] + list(extra) + [self.q, self.t])
		self.assertEqual(res.returncode, 0, res.stderr)
		return out, res

	def test_no_logos_by_default(self):
		out, _ = self.logo_run()
		self.assertEqual([f for f in os.listdir(out) if f.startswith('align_')], [])

	def test_eps_writes_one_logo_per_reported_match(self):
		out, res = self.logo_run('-eps')
		rows = L.parse_tsv(L.read_text(os.path.join(out, 'tomtom.tsv')))[1]
		logos = sorted(f for f in os.listdir(out) if f.endswith('.eps'))
		self.assertEqual(len(logos), len(rows))
		for r in rows:
			sign = r[9]
			self.assertIn('align_%s_0_%s%s.eps' % (r[0], sign, r[1]), logos)
		with open(os.path.join(out, logos[0])) as f:
			self.assertTrue(f.readline().startswith('%!PS-Adobe'))

	def test_png_writes_png_logos(self):
		if not (shutil.which('convert') or shutil.which('magick')) or not shutil.which('gs'):
			self.skipTest('ImageMagick and Ghostscript are needed for PNG logos')
		out, res = self.logo_run('-png')
		pngs = [f for f in os.listdir(out) if f.endswith('.png')]
		self.assertGreater(len(pngs), 0)
		with open(os.path.join(out, pngs[0]), 'rb') as f:
			self.assertEqual(f.read(8), b'\x89PNG\r\n\x1a\n')

	def test_no_ssc_changes_the_eps_logo(self):
		a, _ = self.logo_run('-eps')
		with open(os.path.join(a, sorted(f for f in os.listdir(a) if f.endswith('.eps'))[0])) as f:
			with_ssc = [ln for ln in f.read().split('\n') if not ln.startswith('%%CreationDate')]
		shutil.rmtree(a)
		b, _ = self.logo_run('-eps', '-no-ssc')
		with open(os.path.join(b, sorted(f for f in os.listdir(b) if f.endswith('.eps'))[0])) as f:
			without = [ln for ln in f.read().split('\n') if not ln.startswith('%%CreationDate')]
		self.assertNotEqual(with_ssc, without)


class StandardInput(OptionCase):

	def test_dash_reads_the_target_database_from_stdin(self):
		with open(self.t) as f:
			text = f.read()
		res = L.run_tomtom(['-text', '-evalue', '-thresh', '10', self.q, '-'], cwd=self.tmp, stdin=text)
		self.assertEqual(res.returncode, 0, res.stderr)
		base = self.run_text('-evalue', '-thresh', '10')
		self.assertEqual(self.rows(res), self.rows(base))

	def test_dash_reads_the_query_database_from_stdin(self):
		with open(self.q) as f:
			text = f.read()
		res = L.run_tomtom(['-text', '-evalue', '-thresh', '10', '-', self.t], cwd=self.tmp, stdin=text)
		self.assertEqual(res.returncode, 0, res.stderr)
		base = self.run_text('-evalue', '-thresh', '10')
		self.assertEqual(self.rows(res), self.rows(base))

	def test_stdin_cannot_be_used_twice(self):
		with open(self.t) as f:
			text = f.read()
		res = L.run_tomtom(['-text', self.q, '-', '-'], cwd=self.tmp, stdin=text)
		self.assertEqual(res.returncode, 1)
		self.assertIn('specifies standard input when it is already in use', res.stderr)


class Xalph(OptionCase):

	COMMON = os.path.join(L.SRC_DIR, 'tests', 'common')

	def test_alphabet_mismatch_is_rejected_without_xalph(self):
		cov = os.path.join(self.COMMON, 'dna_with_covalent.meme')
		res = L.run_tomtom(['-text', cov, self.q], cwd=self.tmp)
		self.assertEqual(res.returncode, 1)
		self.assertIn("uses a 'DNA' alphabet when a 'DNA with covalent modifications' alphabet was expected",
			res.stderr)

	def test_xalph_converts_plain_dna_targets_to_the_query_alphabet(self):
		cov = os.path.join(self.COMMON, 'dna_with_covalent.meme')
		res = L.run_tomtom(['-text', '-xalph', '-evalue', '-thresh', '10', cov, self.q], cwd=self.tmp)
		self.assertEqual(res.returncode, 0, res.stderr)
		rows = L.parse_tsv(res.stdout)[1]
		self.assertTrue(rows)
		self.assertTrue({r[1] for r in rows} <= {'q1', 'q2'})

	def test_xalph_cannot_convert_to_a_smaller_alphabet(self):
		cov = os.path.join(self.COMMON, 'dna_with_covalent.meme')
		res = L.run_tomtom(['-text', '-xalph', self.q, cov], cwd=self.tmp)
		self.assertEqual(res.returncode, 1)
		self.assertIn('which is not a subset of the', res.stderr)


if __name__ == '__main__':
	unittest.main()
