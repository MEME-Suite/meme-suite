package au.edu.uq.imb.memesuite.tests;

import static org.junit.Assert.*;

import org.junit.*;
import org.junit.runner.RunWith;
import org.junit.runners.JUnit4;

import java.io.IOException;
import java.io.Reader;
import java.io.StringReader;
import java.io.StringWriter;
import java.util.List;
import java.util.ArrayList;


import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.io.fasta.FastaException;
import au.edu.uq.imb.memesuite.io.fasta.FastaParser;
import au.edu.uq.imb.memesuite.servlet.util.FeedbackHandler;
import au.edu.uq.imb.memesuite.servlet.util.helper.FeedbackFastaWriter;
import au.edu.uq.imb.memesuite.data.SequenceStats;


@RunWith(JUnit4.class)
public class TestFastaParser {
  private final String EMPTY_FASTA_IN = "";
  private final String EMPTY_FASTA_OUT = "";

  @Test
  public void testEmptyFasta() throws IOException, FastaException {
    Reader source = new StringReader(EMPTY_FASTA_IN);
    StringWriter sink = new StringWriter();
    FeedbackRecorder feedback = new FeedbackRecorder();
    SequenceStats stat = new SequenceStats();
    FeedbackFastaWriter writer = new FeedbackFastaWriter(feedback, "test", sink, 100, 0, 0, false, stat);
    // now do the parsing
    FastaParser.parse(source, writer);
    // now test the outputs
    assertEquals(0, feedback.msgs.size());
    assertEquals(0l, stat.getSequenceCount());
    assertEquals(0l, stat.getTotalLength());
    assertEquals(0l, stat.getMinLength());
    assertEquals(0l, stat.getMaxLength());
    assertEquals(0.0, stat.getAverageLength(), 0.0);
    assertEquals(0.0, stat.getStandardDeviationLength(), 0.0);
    assertEquals(Alphabet.PROTEIN, stat.guessAlphabet());
    assertEquals(EMPTY_FASTA_OUT, sink.toString());
  }

  private final String SINGLE_FASTA_IN = 
    ">ce1cg 17 61\n" +
    "TAATGTTTGTGCTGGTTTTTGTGGCATCGGGCGAGAATAGCGCGTGGTGTGAAAGACTGTTTTTTTGATCGTTTTCACAA\n" +
    "AAATGGAAGTCCACAGTCTTGACAG";
  private final String SINGLE_FASTA_OUT = 
    ">ce1cg 17 61\n" +
    "TAATGTTTGTGCTGGTTTTTGTGGCATCGGGCGAGAATAGCGCGTGGTGTGAAAGACTGTTTTTTTGATCGTTTTCACAAAAATGGAAGTCCACAGTCTT\n"+
    "GACAG\n";

  @Test
  public void testSingleFasta() throws IOException, FastaException {
    Reader source = new StringReader(SINGLE_FASTA_IN);
    StringWriter sink = new StringWriter();
    FeedbackRecorder feedback = new FeedbackRecorder();
    SequenceStats stat = new SequenceStats();
    FeedbackFastaWriter writer = new FeedbackFastaWriter(feedback, "test", sink, 100, 0, 0, false, stat);
    // now do the parsing
    FastaParser.parse(source, writer);
    // now test the outputs
    assertEquals(0, feedback.msgs.size());
    assertEquals(1l, stat.getSequenceCount());
    assertEquals(105l, stat.getTotalLength());
    assertEquals(105l, stat.getMinLength());
    assertEquals(105l, stat.getMaxLength());
    assertEquals(105.0, stat.getAverageLength(), 0.0);
    assertEquals(0.0, stat.getStandardDeviationLength(), 0.0);
    assertEquals(Alphabet.DNA, stat.guessAlphabet());
    assertEquals(SINGLE_FASTA_OUT, sink.toString());
  }

  private static class FeedbackRecorder implements FeedbackHandler {
    public List<String> msgs = new ArrayList<String>();
    public void whine(String msg) {
      msgs.add(msg);
    }
  }
}
