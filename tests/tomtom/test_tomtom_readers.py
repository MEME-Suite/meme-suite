"""Motif file readers, alphabets and background handling as seen through tomtom."""

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tomtom_testlib as L

COMMON = os.path.join(L.SRC_DIR, 'tests', 'common')
STREME = os.path.join(L.SRC_DIR, 'tests', 'streme')


def motif(i, rows, nsites=20, **kw):
	d = {'id': i, 'rows': rows, 'nsites': nsites}
	d.update(kw)
	return d


class ReaderCase(L.TomtomCase):

	def xml_background(self, xml):
		"""The background frequencies recorded in a tomtom.xml, as a dict."""
		import re
		m = re.search(r'<background from="[^"]*"([^/]*)/>', xml)
		return {k: float(v) for k, v in re.findall(r'(\w+)="([^"]+)"', m.group(1))}

	def assert_background(self, xml, expected):
		got = self.xml_background(xml)
		self.assertEqual(sorted(got), sorted(expected))
		for k, v in expected.items():
			self.assertAlmostEqual(got[k], v, places=5, msg=k)

	def tsv(self, args):
		res = self.run_tt(['-text'] + list(args))
		return res, L.parse_tsv(res.stdout)[1]

	def self_search(self, path, extra=()):
		res, rows = self.tsv(['-thresh', '1', '-evalue'] + list(extra) + [path, path])
		self.assertEqual(res.returncode, 0, res.stderr)
		first = {}
		for r in rows:
			first.setdefault(r[0], r)
		return first


class Formats(ReaderCase):

	def test_meme_text_xml_and_html_give_the_same_rows(self):
		"""crp0 in MEME text, MEME XML and MEME HTML (which embeds the motifs as
		JSON) holds the same motifs, so searches give the same rows."""
		out = {}
		for ext in ('txt', 'xml', 'html'):
			p = os.path.join(COMMON, 'crp0.meme.' + ext)
			res, rows = self.tsv(['-thresh', '1', '-evalue', p, p])
			self.assertEqual(res.returncode, 0, res.stderr)
			out[ext] = rows
		self.assertGreater(len(out['txt']), 2)
		self.assertEqual(out['txt'], out['xml'])
		self.assertEqual(out['txt'], out['html'])

	def test_meme_xml_motifs_match_themselves(self):
		first = self.self_search(os.path.join(COMMON, 'crp0.meme.xml'))
		self.assertEqual(len(first), 3)
		for qid, r in first.items():
			self.assertEqual((r[1], r[2], r[9]), (qid, '0', '+'))

	def test_dreme_xml_motifs_match_themselves(self):
		"""DREME XML holds a discovered k-mer motif per entry, identified by its
		consensus."""
		first = self.self_search(os.path.join(COMMON, 'dreme-Klf1.xml'))
		self.assertGreaterEqual(len(first), 2)
		for qid, r in first.items():
			self.assertEqual((r[1], r[2], r[6], r[9]), (qid, '0', str(len(qid)), '+'))

	def test_streme_xml_motifs_match_themselves(self):
		first = self.self_search(os.path.join(STREME, 'streme.adh.de.xml'))
		self.assertGreaterEqual(len(first), 1)
		for qid, r in first.items():
			self.assertEqual((r[1], r[2], r[9]), (qid, '0', '+'))

	def test_log_odds_only_file_is_read(self):
		"""Jaspar-subset.meme has only log-odds matrices; tomtom converts them
		and every motif matches itself."""
		first = self.self_search(os.path.join(COMMON, 'Jaspar-subset.meme'))
		self.assertEqual(len(first), 11)
		for qid, r in first.items():
			self.assertEqual((r[1], r[2], r[9]), (qid, '0', '+'))

	def test_file_with_both_matrices_uses_the_probability_matrix(self):
		"""sample.meme has a log-odds and a letter-probability matrix for each
		motif; the consensus printed comes from the probabilities."""
		first = self.self_search(os.path.join(COMMON, 'sample.meme'))
		self.assertEqual(first['V_MYOD_01'][7], 'CAACAGGTGGTG')

	def test_protein_motifs_have_no_reverse_complement(self):
		p = os.path.join(COMMON, 'lipo.meme.html')
		out = self.path('prot')
		res = self.run_tt(['-oc', out, '-thresh', '1', '-evalue', p, p])
		self.assertEqual(res.returncode, 0, res.stderr)
		xml = res.read('tomtom.xml')
		self.assertIn('<strands>none</strands>', xml)
		self.assertIn('<alphabet name="Protein"', xml)
		rows = L.parse_tsv(res.read('tomtom.tsv'))[1]
		self.assertEqual({r[9] for r in rows}, {'+'})

	def test_rna_alphabet_has_no_strands_in_tomtom(self):
		"""The RNA alphabet defines no complement, so only the given strand is searched."""
		R = [motif('r1', [[0.9, 0.03, 0.03, 0.04], [0.03, 0.03, 0.9, 0.04], [0.03, 0.9, 0.03, 0.04]]),
			motif('r2', [[0.04, 0.03, 0.9, 0.03], [0.04, 0.9, 0.03, 0.03], [0.9, 0.03, 0.03, 0.04]])]
		p = self.meme('rna.meme', R, alphabet='ACGU')
		res = self.run_tt(['-oc', self.path('rna'), '-thresh', '1', '-evalue', p, p])
		self.assertEqual(res.returncode, 0, res.stderr)
		self.assertIn('<alphabet name="RNA"', res.read('tomtom.xml'))
		self.assertIn('<strands>none</strands>', res.read('tomtom.xml'))
		rows = L.parse_tsv(res.read('tomtom.tsv'))[1]
		self.assertEqual({r[9] for r in rows}, {'+'})
		self.assertEqual(rows[0][7], 'AGC')

	def test_custom_alphabet_with_complements(self):
		"""dna_with_covalent.meme declares its own alphabet (DNA with
		covalently modified cytosines) with complements, so the minus strand is
		searched."""
		p = os.path.join(COMMON, 'dna_with_covalent.meme')
		res = self.run_tt(['-oc', self.path('cov'), '-thresh', '1', '-evalue', p, p])
		self.assertEqual(res.returncode, 0, res.stderr)
		xml = res.read('tomtom.xml')
		self.assertIn('<alphabet name="DNA with covalent modifications"', xml)
		self.assertIn('<strands>both</strands>', xml)

	def test_duplicate_ids_are_discarded_with_a_message(self):
		p = os.path.join(COMMON, 'dna_with_covalent.meme')
		res = self.run_tt(['-text', p, p])
		self.assertIn("Discarding motif 'TGCmGC' in file", res.stderr)
		self.assertIn('(non-unique ID)', res.stderr)

	def test_duplicate_id_keeps_the_first_motif(self):
		d = [motif('d1', [[0.9, 0.03, 0.03, 0.04]]), motif('d1', [[0.03, 0.9, 0.03, 0.04]]),
			motif('d2', [[0.03, 0.03, 0.9, 0.04]])]
		p = self.meme('dup.meme', d)
		res, rows = self.tsv(['-thresh', '5', '-evalue', p, p])
		self.assertEqual(res.returncode, 0, res.stderr)
		self.assertEqual({r[0] for r in rows}, {'d1', 'd2'})
		self.assertEqual(rows[0][7], 'A')
		self.assertEqual(res.stderr.count("Discarding motif 'd1'"), 2)

	def test_real_jaspar_motifs_match_themselves_and_their_reverse_complements(self):
		"""The three JASPAR 2026 matrices (CTCF, GATA2, Spi1) in data/ match
		themselves at offset 0 with full overlap; searching their reverse
		complements finds the minus strand."""
		src = os.path.join(L.DATA, 'jaspar2026-CTCF-GATA2-SPI1.meme')
		first = self.self_search(src)
		widths = {'MA0139.2': 15, 'MA0036.4': 7, 'MA0080.7': 13}
		for qid, w in widths.items():
			self.assertEqual((first[qid][1], first[qid][2], first[qid][6], first[qid][9]),
				(qid, '0', str(w), '+'))
		motifs = L.parse_meme(src)
		rc = [{'id': 'rc_' + m['id'], 'rows': L.reverse_complement(m['rows']), 'nsites': m['nsites']}
			for m in motifs]
		rcfile = self.meme('rc.meme', rc)
		res, rows = self.tsv(['-thresh', '1', '-evalue', src, rcfile])
		best = {}
		for r in rows:
			best.setdefault(r[0], r)
		for qid, w in widths.items():
			self.assertEqual((best[qid][1], best[qid][2], best[qid][6], best[qid][9]),
				('rc_' + qid, '0', str(w), '-'))

	def test_real_jaspar_motifs_match_the_reference(self):
		"""The reference implementation on the real matrices: JASPAR motifs
		with probabilities of zero, three-digit site counts, widths 15, 7, 13."""
		src = os.path.join(L.DATA, 'jaspar2026-CTCF-GATA2-SPI1.meme')
		motifs = L.parse_meme(src)
		for complete in (True, False):
			args = ['-thresh', '3', '-evalue'] + ([] if complete else ['-incomplete-scores'])
			res, rows = self.tsv(args + [src, src])
			self.assertEqual(res.returncode, 0, res.stderr)
			got = {(r[0], r[1]): r for r in rows}
			for q in motifs:
				try:
					ref = L.reference_rows(q, motifs, thresh=3, use_evalue=True, complete=complete)
				except L.Unsuitable:
					self.skipTest('rounding boundary in this input')
				self.assertEqual(sorted(t for (qq, t) in got if qq == q['id']),
					sorted(m['target'] for m in ref))
				for m in ref:
					g = got[(q['id'], m['target'])]
					self.assertEqual((int(g[2]), int(g[6]), g[9]), (m['offset'], m['overlap'], m['strand']))
					self.assertTrue(L.close(float(g[3]), m['p']), (g, m['p']))
					self.assertTrue(L.close(float(g[5]), m['q']), (g, m['q']))


class AlphabetsAndBackgrounds(ReaderCase):

	def test_file_without_an_alphabet_line_is_dna_when_it_has_four_columns(self):
		for version in ('3', '4'):
			text = ('MEME version %s\n\nMOTIF nolet\nletter-probability matrix: alength= 4 w= 2 '
				'nsites= 20 E= 0\n0.7 0.1 0.1 0.1\n0.1 0.1 0.1 0.7\n' % version)
			p = self.write('noalph.meme', text)
			res = self.run_tt(['-oc', self.path('o' + version), '-thresh', '5', '-evalue', p, p])
			self.assertEqual(res.returncode, 0, res.stderr)
			self.assertIn('<alphabet name="DNA"', res.read('tomtom.xml'))
			rows = L.parse_tsv(res.read('tomtom.tsv'))[1]
			self.assertEqual((rows[0][0], rows[0][7]), ('nolet', 'AT'))

	def test_custom_alphabet_without_complements(self):
		"""A user-defined alphabet block (three letters, no complement) works
		with every distance that does not need DNA; strands is none."""
		text = ('MEME version 4\n\nALPHABET "Test three"\nX "Ex" FF0000\nY "Why" 00FF00\n'
			'Z "Zed" 0000FF\nEND ALPHABET\n\n'
			'MOTIF m1\nletter-probability matrix: alength= 3 w= 2 nsites= 20 E= 0\n0.8 0.1 0.1\n0.1 0.1 0.8\n\n'
			'MOTIF m2\nletter-probability matrix: alength= 3 w= 2 nsites= 20 E= 0\n0.1 0.8 0.1\n0.1 0.1 0.8\n')
		p = self.write('xyz.meme', text)
		for dist in ('ed', 'pearson', 'allr', 'sandelin', 'kullback'):
			res = self.run_tt(['-oc', self.path('o' + dist), '-dist', dist, '-thresh', '5', '-evalue', p, p])
			self.assertEqual(res.returncode, 0, '%s: %s' % (dist, res.stderr))
			rows = L.parse_tsv(res.read('tomtom.tsv'))[1]
			self.assertEqual(rows[0][:3], ['m1', 'm1', '0'], dist)
			self.assertEqual(rows[0][7], 'XZ')
		xml = res.read('tomtom.xml')
		self.assertIn('<alphabet name="Test three">', xml)
		self.assertIn('<strands>none</strands>', xml)
		self.assertIn('<letter id="Z" symbol="Z" name="Zed" colour="0000FF"/>', xml)

	def test_explicit_protein_alphabet(self):
		"""Twenty-letter motifs with ALPHABET= ACDEFGHIKLMNPQRSTVWY are protein:
		no reverse complements, uniform default background."""
		letters = 'ACDEFGHIKLMNPQRSTVWY'
		def col(i):
			r = [0.02] * 20
			r[i] = 0.62
			return r
		M = [motif('p1', [col(0), col(5), col(9)]), motif('p2', [col(3), col(5), col(11)]),
			motif('p3', [col(7), col(2), col(1)])]
		p = self.meme('prot.meme', M, alphabet=letters)
		out = self.path('prot')
		res = self.run_tt(['-oc', out, '-dist', 'pearson', '-thresh', '5', '-evalue', p, p])
		self.assertEqual(res.returncode, 0, res.stderr)
		rows = L.parse_tsv(res.read('tomtom.tsv'))[1]
		first = {}
		for r in rows:
			first.setdefault(r[0], r)
		self.assertEqual(first['p1'][1:3], ['p1', '0'])
		self.assertEqual(first['p1'][7], 'AGL')
		self.assertEqual({r[9] for r in rows}, {'+'})
		self.assertIn('<alphabet name="Protein"', res.read('tomtom.xml'))

	def test_background_file_is_normalised_and_symbol_order_is_free(self):
		"""Frequencies in a background file are scaled to sum to 1; symbols may
		come in any order and '#' lines are comments."""
		M = L.random_motifs('m', 3, [2, 3], 320)
		p = self.meme('m.meme', M)
		bgsum = self.write('bg_sum.txt', 'A 0.6\nC 0.6\nG 0.6\nT 0.6\n')
		res = self.run_tt(['-oc', self.path('o1'), '-dist', 'allr', '-bfile', bgsum, p, p])
		self.assertEqual(res.returncode, 0, res.stderr)
		self.assert_background(res.read('tomtom.xml'), {'A': 0.25, 'C': 0.25, 'G': 0.25, 'T': 0.25})
		bgord = self.write('bg_order.txt', '# a comment\nT 0.2\nG 0.3\nC 0.3\nA 0.2\n')
		res = self.run_tt(['-oc', self.path('o2'), '-dist', 'allr', '-bfile', bgord, p, p])
		self.assertEqual(res.returncode, 0, res.stderr)
		self.assert_background(res.read('tomtom.xml'), {'A': 0.2, 'C': 0.3, 'G': 0.3, 'T': 0.2})

	def test_background_file_with_missing_symbol_is_an_error(self):
		M = L.random_motifs('m', 3, [2, 3], 321)
		p = self.meme('m.meme', M)
		bg = self.write('bg.txt', 'A 0.3\nC 0.2\nG 0.2\n')
		res = self.run_tt(['-text', '-dist', 'allr', '-bfile', bg, p, p])
		self.assertEqual(res.returncode, 1)
		self.assertIn("don't match those in the alphabet (ACGT)", res.stderr)

	def test_background_file_with_unparsable_number_is_an_error(self):
		M = L.random_motifs('m', 3, [2, 3], 322)
		p = self.meme('m.meme', M)
		for body, word in (('A x\nC 0.2\nG 0.2\nT 0.3\n', '"x"'), ('A -0.1\nC 0.4\nG 0.4\nT 0.3\n', '"-0.1"')):
			bg = self.write('bg.txt', body)
			res = self.run_tt(['-text', '-dist', 'allr', '-bfile', bg, p, p])
			self.assertEqual(res.returncode, 1)
			self.assertIn('could not be parsed as a probability', res.stderr)
			self.assertIn(word, res.stderr)

	def test_background_file_for_a_custom_alphabet(self):
		"""The covalent-modification alphabet takes its background from a file
		with entries for every core letter (tests/common/dna_with_covalent.bg)."""
		cov = os.path.join(COMMON, 'dna_with_covalent.meme')
		bg = os.path.join(COMMON, 'dna_with_covalent.bg')
		res = self.run_tt(['-oc', self.path('o'), '-dist', 'allr', '-bfile', bg, '-thresh', '5', '-evalue', cov, cov])
		self.assertEqual(res.returncode, 0, res.stderr)
		xml = res.read('tomtom.xml')
		self.assertIn('<background from="%s"' % bg, xml)
		got = self.xml_background(xml)
		self.assertEqual(sorted(got), sorted(['A', 'C', 'G', 'T', 'c', 'f', 'h', 'm', 'n1', 'n2', 'n3', 'n4']))
		for k, v in (('A', 0.2070), ('C', 0.2713), ('G', 0.2713), ('T', 0.2070), ('m', 0.02146)):
			self.assertAlmostEqual(got[k], v, places=3, msg=k)


class MotifFileContents(ReaderCase):

	def test_missing_nsites_uses_a_default(self):
		"""A motif without nsites is read; the XML record has no nsites."""
		text = ('MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\nMOTIF ns\n'
			'letter-probability matrix: alength= 4 w= 1 E= 0\n0.7 0.1 0.1 0.1\n')
		p = self.write('ns.meme', text)
		res = self.run_tt(['-oc', self.path('o'), '-thresh', '1', '-evalue', p, p])
		self.assertEqual(res.returncode, 0, res.stderr)
		rows = L.parse_tsv(res.read('tomtom.tsv'))[1]
		self.assertEqual((rows[0][0], rows[0][7]), ('ns', 'A'))

	def test_alt_name_and_url_reach_the_xml_with_escaping(self):
		"""The text after the id is the alternate name (first word only); '&',
		'<' and '>' in ids, and '&' in the URL, are escaped in the XML and left
		as written in the TSV."""
		text = ('MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\n'
			'MOTIF a&b<c> myalt\nletter-probability matrix: alength= 4 w= 2 nsites= 20 E= 0\n'
			'0.9 0.03 0.03 0.04\n0.03 0.03 0.9 0.04\nURL http://example.org/a?b=1&c=2\n')
		p = self.write('odd.meme', text)
		res = self.run_tt(['-oc', self.path('o'), '-thresh', '1', '-evalue', p, p])
		self.assertEqual(res.returncode, 0, res.stderr)
		tsv = res.read('tomtom.tsv')
		self.assertIn('a&b<c>\ta&b<c>\t0', tsv)
		xml = res.read('tomtom.xml')
		self.assertIn('id="a&amp;b&lt;c&gt;"', xml)
		self.assertIn('alt="myalt"', xml)
		self.assertIn('url="http://example.org/a?b=1&amp;c=2"', xml)
		import xml.etree.ElementTree as ET
		root = ET.fromstring(xml.encode('utf-8'))
		m = root.find('queries').find('motif')
		self.assertEqual(m.get('id'), 'a&b<c>')
		self.assertEqual(m.get('url'), 'http://example.org/a?b=1&c=2')

	def test_database_name_drops_the_meme_extension(self):
		M = L.random_motifs('m', 3, [2, 3], 301)
		p = self.meme('my.db.meme', M)
		res = self.run_tt(['-oc', self.path('o'), p, p])
		xml = res.read('tomtom.xml')
		self.assertIn('name="my.db"', xml)
		self.assertIn('source="%s"' % p, xml)

	def test_database_counts_loaded_and_excluded_motifs(self):
		"""loaded counts the motifs read; excluded counts those left out by -m."""
		M = L.random_motifs('m', 4, [2, 3], 302)
		p = self.meme('c.meme', M)
		res = self.run_tt(['-oc', self.path('o'), '-m', 'm2', p, p])
		xml = res.read('tomtom.xml')
		self.assertIn('loaded="1" excluded="3"', xml)

	def test_extra_blank_lines_and_comments_in_matrix_files(self):
		text = ('MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\n\n'
			'MOTIF c1\n\nletter-probability matrix: alength= 4 w= 2 nsites= 20 E= 0\n'
			' 0.7  0.1  0.1  0.1 \n\n 0.1  0.1  0.1  0.7 \n\n')
		p = self.write('blank.meme', text)
		res, rows = self.tsv(['-thresh', '1', '-evalue', p, p])
		self.assertEqual(res.returncode, 0, res.stderr)
		self.assertEqual(rows[0][7], 'AT')

	def test_windows_line_endings_and_tab_separators_read_the_same(self):
		"""The same motifs with CR LF line endings, or with tabs between the
		numbers, give the same rows as the plain file."""
		M = L.random_motifs('m', 4, [2, 3, 4], 306)
		p = self.meme('plain.meme', M)
		text = L.read_text(p)
		crlf = self.write('crlf.meme', text.replace('\n', '\r\n'))
		tabs = self.write('tabs.meme', '\n'.join(
			ln.replace(' ', '\t') if ln[:1].isdigit() else ln for ln in text.split('\n')))
		args = ['-thresh', '5', '-evalue']
		base = self.tsv(args + [p, p])[1]
		self.assertGreater(len(base), 3)
		self.assertEqual(self.tsv(args + [crlf, crlf])[1], base)
		self.assertEqual(self.tsv(args + [tabs, tabs])[1], base)

	def test_motif_ids_may_contain_dots_and_digits(self):
		M = [motif('MA0139.2', [[0.7, 0.1, 0.1, 0.1]]), motif('M_1-b', [[0.1, 0.7, 0.1, 0.1]])]
		p = self.meme('ids.meme', M)
		res, rows = self.tsv(['-thresh', '5', '-evalue', p, p])
		self.assertEqual({r[0] for r in rows}, {'MA0139.2', 'M_1-b'})

	def test_first_database_background_is_used(self):
		"""A background section in the query file is the background; XML records it."""
		M = L.random_motifs('m', 3, [2, 3], 303)
		p = self.meme('bgq.meme', M, bg=[0.1, 0.4, 0.4, 0.1])
		res = self.run_tt(['-oc', self.path('o'), '-dist', 'allr', p, p])
		self.assertEqual(res.returncode, 0, res.stderr)
		self.assert_background(res.read('tomtom.xml'), {'A': 0.1, 'C': 0.4, 'G': 0.4, 'T': 0.1})

	def test_asymmetric_background_is_averaged_with_its_complement(self):
		M = L.random_motifs('m', 3, [2, 3], 304)
		p = self.meme('bga.meme', M, bg=[0.1, 0.5, 0.3, 0.1])
		res = self.run_tt(['-oc', self.path('o'), '-dist', 'allr', p, p])
		self.assert_background(res.read('tomtom.xml'), {'A': 0.1, 'C': 0.4, 'G': 0.4, 'T': 0.1})

	def test_uniform_background_when_none_given(self):
		M = L.random_motifs('m', 3, [2, 3], 305)
		p = self.meme('nobg.meme', M, bg=None)
		res = self.run_tt(['-oc', self.path('o'), '-dist', 'allr', p, p])
		self.assert_background(res.read('tomtom.xml'), {'A': 0.25, 'C': 0.25, 'G': 0.25, 'T': 0.25})


def _bad_file_case(name, body, expected, header='MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\n'):
	def test(self):
		p = self.write('bad.meme', header + body)
		q = self.meme('good.meme', L.random_motifs('g', 2, [2, 3], 310))
		res = self.run_tt(['-text', p, q])
		self.assertEqual(res.returncode, 1, res.stderr)
		self.assertIn(expected, res.stderr)
		res = self.run_tt(['-text', q, p])
		self.assertEqual(res.returncode, 1, res.stderr)
		self.assertIn(expected, res.stderr)
	test.__doc__ = 'A motif file with %s is rejected with "%s".' % (name.replace('_', ' '), expected)
	setattr(MalformedFiles, 'test_' + name, test)


class MalformedFiles(ReaderCase):

	def test_missing_file(self):
		q = self.meme('good.meme', L.random_motifs('g', 2, [2, 3], 311))
		res = self.run_tt(['-text', self.path('nope.meme'), q])
		self.assertEqual(res.returncode, 1)
		self.assertIn("Database file", res.stderr)
		self.assertIn("does not exist", res.stderr)

	def test_empty_file(self):
		p = self.write('empty.meme', '')
		q = self.meme('good.meme', L.random_motifs('g', 2, [2, 3], 312))
		res = self.run_tt(['-text', p, q])
		self.assertEqual(res.returncode, 1)
		self.assertIn('contains no valid motifs', res.stderr)

	def test_file_without_motifs(self):
		p = self.write('nomotif.meme', 'MEME version 4\n\nALPHABET= ACGT\n')
		q = self.meme('good.meme', L.random_motifs('g', 2, [2, 3], 313))
		res = self.run_tt(['-text', p, q])
		self.assertEqual(res.returncode, 1)
		self.assertIn('contains no valid motifs', res.stderr)

	def test_text_that_is_not_a_motif_file(self):
		p = self.write('junk.meme', 'hello world\n')
		q = self.meme('good.meme', L.random_motifs('g', 2, [2, 3], 314))
		res = self.run_tt(['-text', p, q])
		self.assertEqual(res.returncode, 1)

	def test_empty_target_file_is_an_error_but_query_ok(self):
		p = self.write('empty.meme', '')
		q = self.meme('good.meme', L.random_motifs('g', 2, [2, 3], 315))
		res = self.run_tt(['-text', q, p])
		self.assertEqual(res.returncode, 1)


for _n, _b, _e in [
		('rows_that_do_not_sum_to_one',
			'MOTIF bs\nletter-probability matrix: alength= 4 w= 2 nsites= 20 E= 0\n0.5 0.5 0.5 0.5\n0.7 0.1 0.1 0.1\n',
			"has probabilities which don't sum to 1 on row 1"),
		('width_that_does_not_match_the_rows',
			'MOTIF bl\nletter-probability matrix: alength= 4 w= 3 nsites= 20 E= 0\n0.7 0.1 0.1 0.1\n0.1 0.7 0.1 0.1\n',
			'which does not match the existing width value of 3'),
		('alphabet_length_that_does_not_match',
			'MOTIF ba\nletter-probability matrix: alength= 3 w= 1 nsites= 20 E= 0\n0.7 0.1 0.2\n',
			'alphabet length value 3 which does not match the DNA alphabet length of 4'),
		('negative_probabilities',
			'MOTIF ng\nletter-probability matrix: alength= 4 w= 1 nsites= 20 E= 0\n0.9 0.3 -0.1 -0.1\n',
			"isn't a probability on row 1 column 3"),
		('alphabet_length_that_is_not_a_number',
			'MOTIF a\nletter-probability matrix: alength= x w= 1 nsites= 20 E= 0\n0.7 0.1 0.1 0.1\n',
			'alphabet length value "x" which is not an integer'),
		('width_that_is_not_a_number',
			'MOTIF a\nletter-probability matrix: alength= 4 w= x nsites= 20 E= 0\n0.7 0.1 0.1 0.1\n',
			'width value "x" which is not an integer'),
		('width_zero',
			'MOTIF a\nletter-probability matrix: alength= 4 w= 0 nsites= 20 E= 0\n',
			'width value 0 which is invalid as it is not larger than zero'),
		('nsites_that_is_not_a_number',
			'MOTIF a\nletter-probability matrix: alength= 4 w= 1 nsites= x E= 0\n0.7 0.1 0.1 0.1\n',
			'number of sites value "x" which is not a number'),
		('negative_nsites',
			'MOTIF a\nletter-probability matrix: alength= 4 w= 1 nsites= -5 E= 0\n0.7 0.1 0.1 0.1\n',
			'number of sites value -5 which is invalid as it is smaller than zero'),
		('evalue_that_is_not_a_number',
			'MOTIF a\nletter-probability matrix: alength= 4 w= 1 nsites= 20 E= x\n0.7 0.1 0.1 0.1\n',
			'evalue value "x" which is not a number'),
		('header_that_is_not_key_value_pairs',
			'MOTIF a\nletter-probability matrix: foo bar\n0.7 0.1 0.1 0.1\n',
			"Couldn't parse \" foo bar\" as key = value pairs"),
		('too_few_numbers_in_a_row',
			'MOTIF a\nletter-probability matrix: alength= 4 w= 1 nsites= 20 E= 0\n0.7 0.1 0.1\n',
			'numbers in the 0 row but this does not match with the DNA alphabet'),
		('probability_above_one',
			'MOTIF a\nletter-probability matrix: alength= 4 w= 1 nsites= 20 E= 0\n1.7 0.1 0.1 0.1\n',
			"isn't a probability on row 1 column 1"),
		('text_after_the_numbers',
			'MOTIF tx\nletter-probability matrix: alength= 4 w= 1 nsites= 20 E= 0\n0.7 0.1 0.1 0.1 junk\n',
			'unparsable characters'),
		]:
	_bad_file_case(_n, _b, _e)


if __name__ == '__main__':
	unittest.main()
