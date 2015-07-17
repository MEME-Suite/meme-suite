import alphabet
import unittest

class TestAlphabetFunctions(unittest.TestCase):

    def test_alphabet_symbol_compare(self):
        """Check that the alphabet symbols are sorted correctly"""
        self.assertEqual(alphabet.alphabetSymbolCompare('A', 'A'), 0)
        self.assertEqual(alphabet.alphabetSymbolCompare('a', 'a'), 0)
        self.assertEqual(alphabet.alphabetSymbolCompare('A', 'a'), -1)
        self.assertEqual(alphabet.alphabetSymbolCompare('a', 'A'), 1)
        self.assertEqual(alphabet.alphabetSymbolCompare('1', '1'), 0)
        self.assertEqual(alphabet.alphabetSymbolCompare('A', '1'), -1)
        self.assertEqual(alphabet.alphabetSymbolCompare('1', 'A'), 1)
        self.assertEqual(alphabet.alphabetSymbolCompare('a', '1'), -1)
        self.assertEqual(alphabet.alphabetSymbolCompare('1', 'a'), 1)
        self.assertEqual(alphabet.alphabetSymbolCompare('.', '.'), 0)
        self.assertEqual(alphabet.alphabetSymbolCompare('A', '.'), -1)
        self.assertEqual(alphabet.alphabetSymbolCompare('.', 'A'), 1)
        self.assertEqual(alphabet.alphabetSymbolCompare('ACGT', 'ACG'), -1)

    def test_dna_symbols(self):
        alph = alphabet.dna()
        # core symbols
        self.assertEqual(alph.getIndex('A'), 0)
        self.assertEqual(alph.getIndex('a'), 0)
        self.assertEqual(alph.getIndex('C'), 1)
        self.assertEqual(alph.getIndex('c'), 1)
        self.assertEqual(alph.getIndex('G'), 2)
        self.assertEqual(alph.getIndex('g'), 2)
        self.assertEqual(alph.getIndex('T'), 3)
        self.assertEqual(alph.getIndex('t'), 3)
        self.assertEqual(alph.getIndex('U'), 3)
        self.assertEqual(alph.getIndex('u'), 3)
        # ambiguous symbols
        self.assertEqual(alph.getIndex('N'), 4) # ACGT
        self.assertEqual(alph.getIndex('n'), 4)
        self.assertEqual(alph.getIndex('X'), 4)
        self.assertEqual(alph.getIndex('x'), 4)
        self.assertEqual(alph.getIndex('V'), 5) # ACG
        self.assertEqual(alph.getIndex('v'), 5)
        self.assertEqual(alph.getIndex('H'), 6) # ACT
        self.assertEqual(alph.getIndex('h'), 6)
        self.assertEqual(alph.getIndex('D'), 7) # AGT
        self.assertEqual(alph.getIndex('d'), 7)
        self.assertEqual(alph.getIndex('B'), 8) # CGT
        self.assertEqual(alph.getIndex('b'), 8)
        self.assertEqual(alph.getIndex('M'), 9) # AC
        self.assertEqual(alph.getIndex('m'), 9)
        self.assertEqual(alph.getIndex('R'), 10) # AG
        self.assertEqual(alph.getIndex('r'), 10)
        self.assertEqual(alph.getIndex('W'), 11) # AT
        self.assertEqual(alph.getIndex('w'), 11)
        self.assertEqual(alph.getIndex('S'), 12) # CG
        self.assertEqual(alph.getIndex('s'), 12)
        self.assertEqual(alph.getIndex('Y'), 13) # CT
        self.assertEqual(alph.getIndex('y'), 13)
        self.assertEqual(alph.getIndex('K'), 14) # GT
        self.assertEqual(alph.getIndex('k'), 14)

    def test_protein_symbols(self):
        alph = alphabet.protein()
        # core symbols
        self.assertEqual(alph.getIndex('A'), 0)
        self.assertEqual(alph.getIndex('a'), 0)
        self.assertEqual(alph.getIndex('C'), 1)
        self.assertEqual(alph.getIndex('c'), 1)
        self.assertEqual(alph.getIndex('D'), 2)
        self.assertEqual(alph.getIndex('d'), 2)
        self.assertEqual(alph.getIndex('E'), 3)
        self.assertEqual(alph.getIndex('e'), 3)
        self.assertEqual(alph.getIndex('F'), 4)
        self.assertEqual(alph.getIndex('f'), 4)
        self.assertEqual(alph.getIndex('G'), 5)
        self.assertEqual(alph.getIndex('g'), 5)
        self.assertEqual(alph.getIndex('H'), 6)
        self.assertEqual(alph.getIndex('h'), 6)
        self.assertEqual(alph.getIndex('I'), 7)
        self.assertEqual(alph.getIndex('i'), 7)
        self.assertEqual(alph.getIndex('K'), 8)
        self.assertEqual(alph.getIndex('k'), 8)
        self.assertEqual(alph.getIndex('L'), 9)
        self.assertEqual(alph.getIndex('l'), 9)
        self.assertEqual(alph.getIndex('M'), 10)
        self.assertEqual(alph.getIndex('m'), 10)
        self.assertEqual(alph.getIndex('N'), 11)
        self.assertEqual(alph.getIndex('n'), 11)
        self.assertEqual(alph.getIndex('P'), 12)
        self.assertEqual(alph.getIndex('p'), 12)
        self.assertEqual(alph.getIndex('Q'), 13)
        self.assertEqual(alph.getIndex('q'), 13)
        self.assertEqual(alph.getIndex('R'), 14)
        self.assertEqual(alph.getIndex('r'), 14)
        self.assertEqual(alph.getIndex('S'), 15)
        self.assertEqual(alph.getIndex('s'), 15)
        self.assertEqual(alph.getIndex('T'), 16)
        self.assertEqual(alph.getIndex('t'), 16)
        self.assertEqual(alph.getIndex('V'), 17)
        self.assertEqual(alph.getIndex('v'), 17)
        self.assertEqual(alph.getIndex('W'), 18)
        self.assertEqual(alph.getIndex('w'), 18)
        self.assertEqual(alph.getIndex('Y'), 19)
        self.assertEqual(alph.getIndex('y'), 19)
        # ambiguous symbols
        self.assertEqual(alph.getIndex('X'), 20) # ACDEFGHIKLMNPQRSTVWY
        self.assertEqual(alph.getIndex('B'), 21) # DN
        self.assertEqual(alph.getIndex('Z'), 22) # EQ
        self.assertEqual(alph.getIndex('J'), 23) # IL


    def test_dna_complements(self):
        alph = alphabet.dna()
        self.assertTrue(alph.isComplementable())
        # core symbols
        self.assertEqual(alph.getComplement('A'), 'T')
        self.assertEqual(alph.getComplement('T'), 'A')
        self.assertEqual(alph.getComplement('C'), 'G')
        self.assertEqual(alph.getComplement('G'), 'C')
        # ambiguous symbols
        self.assertEqual(alph.getComplement('N'), 'N')
        self.assertEqual(alph.getComplement('V'), 'B')
        self.assertEqual(alph.getComplement('H'), 'D')
        self.assertEqual(alph.getComplement('D'), 'H')
        self.assertEqual(alph.getComplement('B'), 'V')
        self.assertEqual(alph.getComplement('M'), 'K')
        self.assertEqual(alph.getComplement('R'), 'Y')
        self.assertEqual(alph.getComplement('W'), 'W')
        self.assertEqual(alph.getComplement('S'), 'S')
        self.assertEqual(alph.getComplement('Y'), 'R')
        self.assertEqual(alph.getComplement('K'), 'M')

    def test_protein_complements(self):
        alph = alphabet.protein()
        self.assertFalse(alph.isComplementable())
        # core symbols
        self.assertIsNone(alph.getComplement('A'))
        self.assertIsNone(alph.getComplement('C'))
        self.assertIsNone(alph.getComplement('D'))
        self.assertIsNone(alph.getComplement('E'))
        self.assertIsNone(alph.getComplement('F'))
        self.assertIsNone(alph.getComplement('G'))
        self.assertIsNone(alph.getComplement('H'))
        self.assertIsNone(alph.getComplement('I'))
        self.assertIsNone(alph.getComplement('K'))
        self.assertIsNone(alph.getComplement('L'))
        self.assertIsNone(alph.getComplement('M'))
        self.assertIsNone(alph.getComplement('N'))
        self.assertIsNone(alph.getComplement('P'))
        self.assertIsNone(alph.getComplement('Q'))
        self.assertIsNone(alph.getComplement('R'))
        self.assertIsNone(alph.getComplement('S'))
        self.assertIsNone(alph.getComplement('T'))
        self.assertIsNone(alph.getComplement('V'))
        self.assertIsNone(alph.getComplement('W'))
        self.assertIsNone(alph.getComplement('Y'))
        # ambiguous symbols
        self.assertIsNone(alph.getComplement('B'))
        self.assertIsNone(alph.getComplement('J'))
        self.assertIsNone(alph.getComplement('Z'))
        self.assertIsNone(alph.getComplement('X'))

    def test_dna_get_aliases(self):
        alph = alphabet.dna()
        self.assertEqual(alph.getAliases(0), "Aa")
        self.assertEqual(alph.getAliases(1), "Cc")
        self.assertEqual(alph.getAliases(2), "Gg")
        self.assertEqual(alph.getAliases(3), "TtUu")
        self.assertEqual(alph.getAliases(4), "NnXx")
        self.assertEqual(alph.getAliases(5), "Vv")
        self.assertEqual(alph.getAliases(6), "Hh")
        self.assertEqual(alph.getAliases(7), "Dd")
        self.assertEqual(alph.getAliases(8), "Bb")
        self.assertEqual(alph.getAliases(9), "Mm")
        self.assertEqual(alph.getAliases(10), "Rr")
        self.assertEqual(alph.getAliases(11), "Ww")
        self.assertEqual(alph.getAliases(12), "Ss")
        self.assertEqual(alph.getAliases(13), "Yy")
        self.assertEqual(alph.getAliases(14), "Kk")
    
    def test_dna_comprising_indexes(self):
        alph = alphabet.dna()
        self.assertEqual(alph.getComprisingIndexes(0), frozenset([0]))
        self.assertEqual(alph.getComprisingIndexes(1), frozenset([1]))
        self.assertEqual(alph.getComprisingIndexes(2), frozenset([2]))
        self.assertEqual(alph.getComprisingIndexes(3), frozenset([3]))
        self.assertEqual(alph.getComprisingIndexes(4), frozenset([0,1,2,3]))
        self.assertEqual(alph.getComprisingIndexes(5), frozenset([0,1,2]))
        self.assertEqual(alph.getComprisingIndexes(6), frozenset([0,1,3]))
        self.assertEqual(alph.getComprisingIndexes(7), frozenset([0,2,3]))
        self.assertEqual(alph.getComprisingIndexes(8), frozenset([1,2,3]))
        self.assertEqual(alph.getComprisingIndexes(9), frozenset([0,1]))
        self.assertEqual(alph.getComprisingIndexes(10), frozenset([0,2]))
        self.assertEqual(alph.getComprisingIndexes(11), frozenset([0,3]))
        self.assertEqual(alph.getComprisingIndexes(12), frozenset([1,2]))
        self.assertEqual(alph.getComprisingIndexes(13), frozenset([1,3]))
        self.assertEqual(alph.getComprisingIndexes(14), frozenset([2,3]))

    def check_pair(self, alph, index):
        pair = alph.getPairIndexes(index)
        self.assertIsNotNone(pair)
        self.assertEqual(len(pair), 2)
        self.assertLess(pair[0], alph.getFullLen())
        self.assertLess(pair[1], alph.getFullLen())
        comprisingSetA = alph.getComprisingIndexes(pair[0])
        comprisingSetB = alph.getComprisingIndexes(pair[1])
        # no overlap in sets
        self.assertEqual(len(comprisingSetA & comprisingSetB), 0)
        # sets combine to equal the target set
        self.assertEqual(comprisingSetA | comprisingSetB, alph.getComprisingIndexes(index))


    def test_dna_pairs(self):
        alph = alphabet.dna()
        self.assertIsNone(alph.getPairIndexes(0))
        self.assertIsNone(alph.getPairIndexes(1))
        self.assertIsNone(alph.getPairIndexes(2))
        self.assertIsNone(alph.getPairIndexes(3))
        self.check_pair(alph, 4)
        self.check_pair(alph, 5)
        self.check_pair(alph, 6)
        self.check_pair(alph, 7)
        self.check_pair(alph, 8)
        self.check_pair(alph, 9)
        self.check_pair(alph, 10)
        self.check_pair(alph, 11)
        self.check_pair(alph, 12)
        self.check_pair(alph, 13)
        self.check_pair(alph, 14)

    def test_dna_valid_string(self):
        alph = alphabet.dna()
        self.assertTrue(alph.isValidString(""))
        self.assertTrue(alph.isValidString("ACGTURYSWKMBDHVNXacgturyswkmbdhvnx"))

    def test_find_symbol(self):
        alph = alphabet.dna()
        # test the convential definitions
        self.assertEqual(alph.findSymbol("ACGT"), 'N')
        self.assertEqual(alph.findSymbol("ACG"), 'V')
        self.assertEqual(alph.findSymbol("ACT"), 'H')
        self.assertEqual(alph.findSymbol("AGT"), 'D')
        self.assertEqual(alph.findSymbol("CGT"), 'B')
        self.assertEqual(alph.findSymbol("AC"), 'M')
        self.assertEqual(alph.findSymbol("AG"), 'R')
        self.assertEqual(alph.findSymbol("AT"), 'W')
        self.assertEqual(alph.findSymbol("CG"), 'S')
        self.assertEqual(alph.findSymbol("CT"), 'Y')
        self.assertEqual(alph.findSymbol("GT"), 'K')
        self.assertEqual(alph.findSymbol("A"), 'A')
        self.assertEqual(alph.findSymbol("C"), 'C')
        self.assertEqual(alph.findSymbol("G"), 'G')
        self.assertEqual(alph.findSymbol("T"), 'T')
        # test alias of core symbol
        self.assertEqual(alph.findSymbol("U"), 'T')
        # test combining with ambiguity characters
        self.assertEqual(alph.findSymbol("MR"), 'V')
        self.assertEqual(alph.findSymbol("kA"), 'D')
        self.assertEqual(alph.findSymbol("dkc"), 'N')
        # test non-alphabet characters causing None
        self.assertIsNone(alph.findSymbol("ACE"))

    def test_translator(self):
        alph = alphabet.dna()
        tr = alph.translator()
        self.assertEqual("acgt".translate(tr), "ACGT")
        
    def test_alphabet_equality(self):
        dna1 = alphabet.dna()
        dna2 = alphabet.dna()
        rna1 = alphabet.rna()
        rna2 = alphabet.rna()
        protein1 = alphabet.protein()
        protein2 = alphabet.protein()
        self.assertEqual(dna1, dna2)
        self.assertEqual(rna1, rna2)
        self.assertEqual(protein1, protein2)
        self.assertNotEqual(dna1, rna1)
        self.assertNotEqual(dna1, protein1)
        self.assertNotEqual(rna1, protein1)

    def test_alphabet_from_name(self):
        dna = alphabet.dna()
        rna = alphabet.rna()
        protein = alphabet.protein()
        self.assertEqual(alphabet.getByName("DNA"), dna)
        self.assertEqual(alphabet.getByName("RNA"), rna)
        self.assertEqual(alphabet.getByName("Protein"), protein)
        

    def test_alphabet_from_string(self):
        dna = alphabet.dna()
        rna = alphabet.rna()
        protein = alphabet.protein()
        self.assertEqual(alphabet.getBySeq("ACG"), dna)
        self.assertEqual(alphabet.getBySeq("ACGT"), dna)
        self.assertEqual(alphabet.getBySeq("ACGU"), rna)
        self.assertEqual(alphabet.getBySeq("ACDEFGHIKLMNPQRSTVWY"), protein)
        self.assertEqual(alphabet.getBySeq("TCACTATCTGCCTCCCACTTCGGCAGCTTAGGCAGTGGCCACTAAATAAACCAGTTCCCCTCTCTGAGAATACTGCTGTAGTCTGACCTACAAAGGTTGTGGTAAGAGTCTTGGTGGAATCTGAGAGAGGTNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNGAAAGACAGACAGGCTTTTGAGAGACACTCCTACATGAAAAGAGCAATCTTGAGTTGTGGCATGTGACAAGTTCCTCTAGGACAGGNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNCCCGTTGAAATGGTAACTCCGTTGCTTTCAGATCTGTGCCTTCACTTGACTTGAAAA"), dna)
        self.assertEqual(alphabet.getBySeq("MSGSRRKATPASRTRVGNYEMGRTLGEGSFAKVKYAKNTVTGDQAAIKILDREKVFRHKMVEQLKREISTMKLIKHPNVVEIIEVMASKTKIYIVLELVNGGELFDKIAQQGRLKEDEARRYFQQLINAVDYCHSRGVYHRDLKPENLILDANGVLKVSDFGLSAFSRQVREDGLLHTACGTPNYVAPEVLSDKGYDGAAADVWSCGVILFVLMAGYLPFDEPNLMTLYKRICKAEFSCPPWFSQGAKRVIKRILEPNPITRISIAELLEDEWFKKGYKPPSFDQDDEDITIDDVDAAFSNSKECLVTEKKEKPVSMNAFELISSSSEFSLENLFEKQAQLVKKETRFTSQRSASEIMSKMEETAKPLGFNVRKDNYKIKMKGDKSGRKGQLSVATEVFEVAPSLHVVELRKTGGDTLEFHKFYKNFSSGLKDVVWNTDAAAEEQKQ"), protein)
        self.assertEqual(alphabet.getBySeq("UCACUAUCUGCCUCCCACUUCGGCAGCUUAGGCAGUGGCCACUAAAUAAACCAGUUCCCCUCUCUGAGAAUACUGCUGUAGUCUGACCUACAAAGGUUGUGGUAAGAGUCUUGGUGGAAUCUGAGAGAGGUNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNGAAAGACAGACAGGCUUUUGAGAGACACUCCUACAUGAAAAGAGCAAUCUUGAGUUGUGGCAUGUGACAAGUUCCUCUAGGACAGGNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNCCCGUUGAAAUGGUAACUCCGUUGCUUUCAGAUCUGUGCCUUCACUUGACUUGAAAA"), rna)

if __name__ == '__main__':
    unittest.main()
