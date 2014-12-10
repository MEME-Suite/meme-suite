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
        # test combining with ambiguity characters
        self.assertEqual(alph.findSymbol("MR"), 'V')
        self.assertEqual(alph.findSymbol("kA"), 'D')
        self.assertEqual(alph.findSymbol("dkc"), 'N')
        # test non-alphabet characters causing None
        self.assertIsNone(alph.findSymbol("ACE"))
        
        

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
