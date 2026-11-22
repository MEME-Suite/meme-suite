"""The output files of tomtom: tomtom.tsv, tomtom.xml and tomtom.html."""

import json
import os
import re
import sys
import unittest
import xml.etree.ElementTree as ET

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tomtom_testlib as L


class OutputCase(L.TomtomCase):

	def setUp(self):
		super(OutputCase, self).setUp()
		self.Q = L.random_motifs('q', 3, [3, 2, 4], 401)
		self.T = L.random_motifs('t', 5, [2, 3, 4], 402)
		self.q = self.meme('q.meme', self.Q)
		self.t = self.meme('t.meme', self.T)
		self.out = self.path('out')

	def run_out(self, *args):
		res = self.run_tt(['-oc', self.out] + list(args) + [self.q, self.t])
		self.assertEqual(res.returncode, 0, res.stderr)
		return res

	def xml(self, res):
		return ET.fromstring(res.read('tomtom.xml').encode('utf-8'))

	def html_data(self, res):
		text = res.read('tomtom.html')
		m = re.search(r'var data = (\{.*?\n      \});', text, re.S)
		self.assertIsNotNone(m, 'no data object in tomtom.html')
		return json.loads(m.group(1))


class Tsv(OutputCase):

	def test_header_columns(self):
		res = self.run_out('-evalue', '-thresh', '10')
		header, rows, comments = L.parse_tsv(res.read('tomtom.tsv'))
		self.assertEqual(header, ['Query_ID', 'Target_ID', 'Optimal_offset', 'p-value',
			'E-value', 'q-value', 'Overlap', 'Query_consensus', 'Target_consensus', 'Orientation'])

	def test_rows_have_ten_well_formed_fields(self):
		res = self.run_out('-evalue', '-thresh', '10')
		_, rows, _ = L.parse_tsv(res.read('tomtom.tsv'))
		self.assertGreater(len(rows), 5)
		widths = {m['id']: len(m['rows']) for m in self.Q + self.T}
		for r in rows:
			self.assertEqual(len(r), 10, r)
			int(r[2])
			self.assertTrue(0 < float(r[3]) <= 1, r)
			self.assertGreaterEqual(float(r[4]), 0)
			self.assertTrue(0 <= float(r[5]) <= 1, r)
			self.assertTrue(1 <= int(r[6]) <= min(widths[r[0]], widths[r[1]]), r)
			self.assertEqual(len(r[7]), widths[r[0]], r)
			self.assertEqual(len(r[8]), widths[r[1]], r)
			self.assertIn(r[9], '+-')
			self.assertTrue(set(r[7] + r[8]) <= set('ACGT'), r)

	def test_footer_comment_lines(self):
		res = self.run_out()
		text = res.read('tomtom.tsv')
		_, _, comments = L.parse_tsv(text)
		self.assertEqual(len(comments), 3)
		self.assertTrue(comments[0].startswith('# Tomtom (Motif Comparison Tool): Version '))
		self.assertIn('compiled on', comments[0])
		self.assertTrue(comments[1].startswith('# The format of this file is described at '))
		self.assertTrue(comments[1].endswith('doc/tomtom-output-format.html.'))
		self.assertTrue(comments[2].startswith('# tomtom -oc '))
		self.assertTrue(comments[2].endswith(self.t))
		# a blank line separates the rows from the comments
		self.assertIn('\n\n# Tomtom', text)

	def test_no_matches_leaves_header_and_footer_only(self):
		res = self.run_out('-thresh', '0')
		header, rows, comments = L.parse_tsv(res.read('tomtom.tsv'))
		self.assertEqual(rows, [])
		self.assertEqual(len(comments), 3)

	def test_p_values_are_not_larger_than_e_values_times_one(self):
		"""The E-value is the p-value times the number of targets (5)."""
		res = self.run_out('-evalue', '-thresh', '10')
		_, rows, _ = L.parse_tsv(res.read('tomtom.tsv'))
		for r in rows:
			self.assertTrue(L.close(float(r[4]), float(r[3]) * 5, rel=1e-4), r)

	def test_same_input_gives_same_rows(self):
		a = self.run_out('-evalue', '-thresh', '10')
		rows_a = L.parse_tsv(a.read('tomtom.tsv'))[1]
		out2 = self.path('out2')
		b = self.run_tt(['-oc', out2, '-evalue', '-thresh', '10', self.q, self.t])
		rows_b = L.parse_tsv(b.read('tomtom.tsv'))[1]
		self.assertEqual(rows_a, rows_b)


class Xml(OutputCase):

	def test_root_and_sections(self):
		res = self.run_out('-evalue', '-thresh', '10')
		root = self.xml(res)
		self.assertEqual(root.tag, 'tomtom')
		version = L.run_tomtom(['-version']).stdout.strip()
		self.assertEqual(root.get('version'), version)
		self.assertTrue(root.get('release'))
		self.assertEqual([c.tag for c in root],
			['model', 'query_dbs', 'target_dbs', 'queries', 'targets', 'matches', 'runtime'])
		self.assertTrue(res.read('tomtom.xml').startswith("<?xml version='1.0' encoding='UTF-8' standalone='yes'?>"))

	def test_model_section_records_the_options(self):
		res = self.run_out('-evalue', '-thresh', '7', '-dist', 'kullback', '-norc')
		model = self.xml(res).find('model')
		cmd = model.find('command_line').text
		self.assertTrue(cmd.startswith('tomtom -oc '))
		self.assertIn('-evalue -thresh 7 -dist kullback -norc', cmd)
		self.assertEqual(model.find('distance_measure').get('value'), 'kullback')
		self.assertEqual(model.find('threshold').get('type'), 'evalue')
		self.assertEqual(model.find('threshold').text, '7')
		self.assertEqual(model.find('strands').text, 'forward')
		bg = model.find('background')
		self.assertEqual(bg.get('from'), '--query--')
		self.assertEqual(sorted(k for k in bg.attrib if k != 'from'), ['A', 'C', 'G', 'T'])
		alph = model.find('alphabet')
		self.assertEqual(alph.get('name'), 'DNA')
		self.assertEqual([l.get('symbol') for l in alph.findall('letter')][:4], list('ACGT'))
		self.assertEqual(alph.findall('letter')[0].get('complement'), 'T')
		self.assertTrue(model.find('host').text)
		self.assertTrue(model.find('when').text)

	def test_default_threshold_type_is_qvalue_and_strands_both(self):
		res = self.run_out()
		model = self.xml(res).find('model')
		self.assertEqual(model.find('threshold').get('type'), 'qvalue')
		self.assertEqual(model.find('threshold').text, '0.5')
		self.assertEqual(model.find('strands').text, 'both')
		self.assertEqual(model.find('distance_measure').get('value'), 'ed')

	def test_database_elements(self):
		t2 = self.meme('t2.meme', L.random_motifs('u', 2, [2], 403))
		res = self.run_tt(['-oc', self.out, '-evalue', '-thresh', '10', self.q, self.t, t2])
		root = self.xml(res)
		qdb = root.find('query_dbs').findall('db')
		tdb = root.find('target_dbs').findall('db')
		self.assertEqual(len(qdb), 1)
		self.assertEqual(len(tdb), 2)
		self.assertEqual((qdb[0].get('source'), qdb[0].get('name'), qdb[0].get('loaded'), qdb[0].get('excluded')),
			(self.q, 'q', '3', '0'))
		self.assertEqual((tdb[0].get('name'), tdb[0].get('loaded')), ('t', '5'))
		self.assertEqual((tdb[1].get('name'), tdb[1].get('loaded')), ('t2', '2'))
		self.assertTrue(qdb[0].get('last_mod_date'))

	def test_matches_agree_with_the_tsv(self):
		"""Every TSV row appears once in the XML with the same offset, strand and
		values (the XML keeps three significant digits)."""
		res = self.run_out('-evalue', '-thresh', '10')
		root = self.xml(res)
		queries = root.find('queries').findall('motif')
		targets = root.find('targets').findall('motif')
		tsv = L.parse_tsv(res.read('tomtom.tsv'))[1]
		xml_rows = []
		for qel in root.find('matches').findall('query'):
			qid = queries[int(qel.get('idx'))].get('id')
			for tel in qel.findall('target'):
				tid = targets[int(tel.get('idx'))].get('id')
				xml_rows.append((qid, tid, tel.get('off'), 'y' == tel.get('rc'),
					float(tel.get('pv')), float(tel.get('ev')), float(tel.get('qv'))))
		self.assertEqual(len(xml_rows), len(tsv))
		for x, r in zip(xml_rows, tsv):
			self.assertEqual((x[0], x[1], x[2]), (r[0], r[1], r[2]))
			self.assertEqual(x[3], r[9] == '-')
			for xv, tv in zip(x[4:], r[3:6]):
				self.assertTrue(L.close(xv, float(tv), rel=6e-3), (x, r))

	def test_value_format_in_matches(self):
		res = self.run_out('-evalue', '-thresh', '10')
		for t in self.xml(res).iter('target'):
			for a in ('pv', 'ev', 'qv'):
				self.assertRegex(t.get(a), r'^\d\.\d\de[+-]\d\d$')

	def test_norc_has_no_rc_attribute(self):
		res = self.run_out('-evalue', '-thresh', '10', '-norc')
		targets = list(self.xml(res).iter('target'))
		self.assertTrue(targets)
		self.assertTrue(all('rc' not in t.attrib for t in targets))

	def test_rc_attribute_marks_the_minus_strand(self):
		res = self.run_out('-evalue', '-thresh', '10')
		rcs = {t.get('rc') for t in self.xml(res).iter('target')}
		self.assertEqual(rcs, {'y', 'n'})
		tsv = L.parse_tsv(res.read('tomtom.tsv'))[1]
		self.assertEqual(sum(1 for t in self.xml(res).iter('target') if t.get('rc') == 'y'),
			sum(1 for r in tsv if r[9] == '-'))

	def test_motif_records_hold_pseudocounted_probabilities(self):
		"""Each <pos> holds the column after the pseudocount, as written with %g."""
		res = self.run_out('-evalue', '-thresh', '10')
		root = self.xml(res)
		byid = {m['id']: m for m in self.Q}
		for el in root.find('queries').findall('motif'):
			src = byid[el.get('id')]
			self.assertEqual(int(el.get('length')), len(src['rows']))
			self.assertEqual(el.get('nsites'), str(src['nsites']))
			pos = el.findall('pos')
			want = L.pseudo_apply(src['rows'], src['nsites'], 0.1, [0.25] * 4)
			self.assertEqual(len(pos), len(want))
			for p, w in zip(pos, want):
				for letter, v in zip('ACGT', w):
					self.assertAlmostEqual(float(p.get(letter)), v, places=5)

	def test_only_matched_targets_are_listed(self):
		res = self.run_out('-thresh', '0.05')
		root = self.xml(res)
		listed = {m.get('id') for m in root.find('targets').findall('motif')}
		matched = {r[1] for r in L.parse_tsv(res.read('tomtom.tsv'))[1]}
		self.assertEqual(listed, matched)

	def test_every_query_is_listed_even_without_matches(self):
		res = self.run_out('-thresh', '0')
		root = self.xml(res)
		self.assertEqual(sorted(m.get('id') for m in root.find('queries').findall('motif')),
			['q1', 'q2', 'q3'])
		self.assertEqual(len(root.find('targets').findall('motif')), 0)
		self.assertEqual(len(root.find('matches').findall('query')), 0)

	def test_runtime_element(self):
		res = self.run_out()
		rt = self.xml(res).find('runtime')
		self.assertGreaterEqual(float(rt.get('seconds')), 0)
		self.assertGreaterEqual(int(rt.get('cycles')), 0)

	def test_command_line_quotes_arguments_with_spaces(self):
		spaced = self.path('dir with space')
		os.mkdir(spaced)
		q = self.meme(os.path.join('dir with space', 'q.meme'), self.Q)
		res = self.run_tt(['-oc', self.out, q, self.t])
		self.assertIn('&quot;%s&quot;' % q, res.read('tomtom.xml'))
		self.assertEqual(self.xml(res).find('model').find('command_line').text.count('"'), 2)


class Html(OutputCase):

	def test_page_embeds_the_results(self):
		res = self.run_out('-evalue', '-thresh', '10')
		text = res.read('tomtom.html')
		self.assertTrue(text.startswith('<!DOCTYPE HTML>'))
		self.assertIn('<title>Tomtom Results</title>', text)
		data = self.html_data(res)
		for key in ('program', 'version', 'release', 'cmd', 'options', 'alphabet', 'background',
				'query_dbs', 'target_dbs', 'queries', 'targets', 'all_matches', 'runtime'):
			self.assertIn(key, data)
		self.assertEqual(data['program'], 'Tomtom')
		self.assertEqual(data['version'], L.run_tomtom(['-version']).stdout.strip())

	def test_options_and_command_line(self):
		res = self.run_out('-evalue', '-thresh', '3', '-dist', 'pearson')
		data = self.html_data(res)
		self.assertEqual(data['cmd'][0], 'tomtom')
		self.assertEqual(data['cmd'][-2:], [self.q, self.t])
		self.assertEqual(data['options'], {'strands': 'both', 'distance_measure': 'pearson',
			'threshold_type': 'evalue', 'threshold_value': 3, 'background_source': '--query--'})
		self.assertEqual(data['alphabet']['name'], 'DNA')
		self.assertEqual(data['alphabet']['ncore'], 4)
		self.assertEqual(len(data['background']), 4)

	def test_queries_targets_and_matches_agree_with_the_xml(self):
		res = self.run_out('-evalue', '-thresh', '10')
		data = self.html_data(res)
		root = self.xml(res)
		self.assertEqual([m['id'] for m in data['queries']],
			[m.get('id') for m in root.find('queries').findall('motif')])
		self.assertEqual([m['id'] for m in data['targets']],
			[m.get('id') for m in root.find('targets').findall('motif')])
		self.assertEqual([m['len'] for m in data['targets']],
			[int(m.get('length')) for m in root.find('targets').findall('motif')])
		xml_matches = []
		for q in root.find('matches').findall('query'):
			xml_matches.append((int(q.get('idx')), [(int(t.get('idx')), t.get('rc') == 'y',
				int(t.get('off')), t.get('pv'), t.get('ev'), t.get('qv')) for t in q.findall('target')]))
		html_matches = [(q['idx'], [(m['idx'], m['rc'], m['off'], m['pv'], m['ev'], m['qv'])
			for m in q['matches']]) for q in data['all_matches']]
		self.assertEqual(html_matches, xml_matches)

	def test_pwm_in_the_page_is_the_pseudocounted_motif(self):
		res = self.run_out('-evalue', '-thresh', '10')
		data = self.html_data(res)
		src = {m['id']: m for m in self.Q}[data['queries'][0]['id']]
		want = L.pseudo_apply(src['rows'], src['nsites'], 0.1, [0.25] * 4)
		for got, w in zip(data['queries'][0]['pwm'], want):
			for g, e in zip(got, w):
				self.assertAlmostEqual(g, e, places=5)

	def test_database_records(self):
		res = self.run_out('-evalue', '-thresh', '10')
		data = self.html_data(res)
		self.assertEqual(data['query_dbs'][0]['source'], self.q)
		self.assertEqual(data['target_dbs'][0]['loaded'], 5)
		self.assertEqual(data['target_dbs'][0]['excluded'], 0)

	def test_missing_html_converter_still_writes_tsv_and_xml(self):
		"""If tomtom_xml_to_html cannot be found, the tsv and xml are written, a
		warning is printed and the exit status is 1."""
		libexec = None
		try:
			with open(os.path.join(L.BUILD, 'src', 'dir.h')) as f:
				m = re.search(r'#define LIBEXEC_DIR "([^"]*)"', f.read())
				libexec = m.group(1).strip() if m else None
		except (IOError, OSError, TypeError):
			pass
		if libexec and os.path.exists(os.path.join(libexec, 'tomtom_xml_to_html')):
			self.skipTest('an installed tomtom_xml_to_html would be found')
		empty = self.path('empty-bin')
		os.mkdir(empty)
		env = L.tomtom_env()
		env['MEME_BIN_DIRS'] = empty
		env['MEME_LIBEXEC_DIR'] = empty
		import subprocess
		p = subprocess.run([L.TOMTOM, '-oc', self.out, self.q, self.t], env=env, cwd=self.tmp,
			stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
		self.assertEqual(p.returncode, 1, p.stderr)
		self.assertIn('could not find tomtom_xml_to_html', p.stderr)
		self.assertTrue(os.path.exists(os.path.join(self.out, 'tomtom.tsv')))
		self.assertTrue(os.path.exists(os.path.join(self.out, 'tomtom.xml')))
		self.assertFalse(os.path.exists(os.path.join(self.out, 'tomtom.html')))


class OutputFailures(OutputCase):

	def test_unwritable_tsv_is_an_error(self):
		"""A directory where tomtom.tsv should go makes the run fail with a message."""
		os.makedirs(os.path.join(self.out, 'tomtom.tsv'))
		res = self.run_tt(['-oc', self.out, self.q, self.t])
		self.assertEqual(res.returncode, 1)
		self.assertIn('Unable to open', res.stderr)
		self.assertIn('tomtom.tsv', res.stderr)

	def test_unwritable_xml_is_an_error(self):
		os.makedirs(os.path.join(self.out, 'tomtom.xml'))
		res = self.run_tt(['-oc', self.out, self.q, self.t])
		self.assertEqual(res.returncode, 1)
		self.assertIn('Unable to open', res.stderr)
		self.assertIn('tomtom.xml', res.stderr)
		self.assertTrue(os.path.exists(os.path.join(self.out, 'tomtom.tsv')))

	def test_failing_html_converter_is_reported(self):
		"""When tomtom_xml_to_html exits with an error, tomtom warns and exits 1
		but the tsv and xml are complete."""
		import stat
		import subprocess
		fake = self.path('fakebin')
		os.mkdir(fake)
		prog = os.path.join(fake, 'tomtom_xml_to_html')
		with open(prog, 'w') as f:
			f.write('#!/bin/sh\nexit 3\n')
		os.chmod(prog, os.stat(prog).st_mode | stat.S_IXUSR)
		env = L.tomtom_env()
		env['MEME_BIN_DIRS'] = fake
		p = subprocess.run([L.TOMTOM, '-oc', self.out, self.q, self.t], env=env, cwd=self.tmp,
			stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
		self.assertEqual(p.returncode, 1, p.stderr)
		self.assertIn('tomtom_xml_to_html exited abnormally', p.stderr)
		self.assertTrue(os.path.exists(os.path.join(self.out, 'tomtom.tsv')))
		self.assertTrue(os.path.exists(os.path.join(self.out, 'tomtom.xml')))


if __name__ == '__main__':
	unittest.main()
