package au.edu.uq.imb.memesuite.tests;

import static org.junit.Assert.*;

import org.junit.Test;
import org.junit.Ignore;
import org.junit.runner.RunWith;
import org.junit.runners.JUnit4;

import au.edu.uq.imb.memesuite.Alphabet;

@RunWith(JUnit4.class)
public class TestAlphabet {
  private static long[] noCounts = {
    0l, 0l, 0l, 0l, 0l, 0l, 0l, 0l, 0l, 0l, // A - J
    0l, 0l, 0l, 0l, 0l, 0l, 0l, 0l, 0l, 0l, // K - T
    0l, 0l, 0l, 0l, 0l, 0l, // U - Z
    0l // other
  };
  private static long[] rnaCounts = {
    5l, 0l, 5l, 0l, 0l, 0l, 5l, 0l, 0l, 0l, // A - J (A = 5, C = 5, G = 5)
    0l, 0l, 0l, 5l, 0l, 0l, 0l, 0l, 0l, 0l, // K - T (N = 5)
    5l, 0l, 0l, 0l, 0l, 0l, // U - Z (U = 5)
    0l // other
  };
  // counts from crp0.s
  private static long[] dnaCounts = {
    572l, 0l, 345l, 0l, 0l, 0l, 395l, 0l, 0l, 0l, // A - J
    0l, 0l, 0l, 0l, 0l, 0l, 0l, 0l, 0l, 578l, // K - T
    0l, 0l, 0l, 0l, 0l, 0l, // U - Z
    0l // other
  };
  // counts from lipocalin.s
  private static long[] proteinCounts = {
    65l, 0l, 26l, 62l, 70l, 39l, 52l, 23l, 43l, 0l, // A - J
    78l, 79l, 16l, 48l, 0l, 29l, 26l, 28l, 53l, 43l, // K - T
    0l, 63l, 15l, 0l, 45l, 0l, // U - Z
    0l // other
  };
  

  @Test
  public void testNoCounts() {
    assertSame(Alphabet.PROTEIN, Alphabet.guess(noCounts));
  }

  @Test
  public void testRNACounts() {
    assertSame(Alphabet.RNA, Alphabet.guess(rnaCounts));
  }

  @Test
  public void testDNACounts() {
    assertSame(Alphabet.DNA, Alphabet.guess(dnaCounts));
  }

  @Test
  public void testProteinCounts() {
    assertSame(Alphabet.PROTEIN, Alphabet.guess(proteinCounts));
  }
}
