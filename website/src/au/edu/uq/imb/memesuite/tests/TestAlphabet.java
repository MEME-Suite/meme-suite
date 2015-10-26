package au.edu.uq.imb.memesuite.tests;

import static org.junit.Assert.*;

import au.edu.uq.imb.memesuite.data.AlphStd;
import org.junit.Test;
import org.junit.runner.RunWith;
import org.junit.runners.JUnit4;

import java.util.Arrays;

@RunWith(JUnit4.class)
public class TestAlphabet {

  @Test
  public void testNoCounts() {
    long[] counts = new long[129];
    Arrays.fill(counts, 0l);
    assertSame(AlphStd.RNA, AlphStd.guess(counts));
  }

  @Test
  public void testRNACounts() {
    long[] counts = new long[129];
    Arrays.fill(counts, 0l);
    counts['A'] = 5;
    counts['C'] = 5;
    counts['G'] = 5;
    counts['U'] = 5;
    assertSame(AlphStd.RNA, AlphStd.guess(counts));
  }

  @Test
  public void testRNA2Counts() {
    long[] counts = new long[129];
    Arrays.fill(counts, 0l);
    counts['a'] = 5;
    counts['c'] = 5;
    counts['g'] = 5;
    counts['u'] = 5;
    assertSame(AlphStd.RNA, AlphStd.guess(counts));
  }

  @Test
  public void testDNACounts() {
    long[] counts = new long[129];
    Arrays.fill(counts, 0l);
    counts['A'] = 5;
    counts['C'] = 5;
    counts['G'] = 5;
    counts['T'] = 5;
    assertSame(AlphStd.DNA, AlphStd.guess(counts));
  }

  @Test
  public void testDNA2Counts() {
    long[] counts = new long[129];
    Arrays.fill(counts, 0l);
    counts['a'] = 5;
    counts['c'] = 5;
    counts['g'] = 5;
    counts['t'] = 5;
    assertSame(AlphStd.DNA, AlphStd.guess(counts));
  }

  @Test
  public void testProteinCounts() {
    long[] counts = new long[129];
    Arrays.fill(counts, 0l);
    counts['A'] = 65l;
    counts['C'] = 26l;
    counts['D'] = 62l;
    counts['E'] = 70l;
    counts['F'] = 39l;
    counts['G'] = 52l;
    counts['H'] = 23l;
    counts['I'] = 43l;
    counts['K'] = 78l;
    counts['L'] = 79l;
    counts['M'] = 16l;
    counts['N'] = 48l;
    counts['P'] = 29l;
    counts['Q'] = 26l;
    counts['R'] = 28l;
    counts['S'] = 53l;
    counts['T'] = 43l;
    counts['V'] = 63l;
    counts['W'] = 15l;
    counts['Y'] = 45l;
    assertSame(AlphStd.PROTEIN, AlphStd.guess(counts));
  }
}
