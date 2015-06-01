package au.edu.uq.imb.memesuite.tests;

import static org.junit.Assert.*;

import org.junit.*;
import org.junit.runner.RunWith;
import org.junit.runners.JUnit4;

import java.io.*;
import java.util.List;
import java.util.ArrayList;


import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.io.fasta.FastaException;
import au.edu.uq.imb.memesuite.io.fasta.FastaParser;
import au.edu.uq.imb.memesuite.servlet.util.FeedbackHandler;
import au.edu.uq.imb.memesuite.servlet.util.FeedbackFastaWriter;
import au.edu.uq.imb.memesuite.data.SequenceStats;


@RunWith(JUnit4.class)
public class TestFastaParser {
  private final String EMPTY_FASTA_IN = "";
  private final String EMPTY_FASTA_OUT = "";

  @Test
  public void testEmptyFasta() throws IOException, FastaException {
    InputStream source = new ByteArrayInputStream(EMPTY_FASTA_IN.getBytes("UTF-8"));
    ByteArrayOutputStream sink = new ByteArrayOutputStream();
    FeedbackRecorder feedback = new FeedbackRecorder();
    SequenceStats stat = new SequenceStats();
    FeedbackFastaWriter writer = new FeedbackFastaWriter(feedback, "test", sink);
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
    assertEquals(EMPTY_FASTA_OUT, sink.toString("UTF-8"));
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
    InputStream source = new ByteArrayInputStream(SINGLE_FASTA_IN.getBytes("UTF-8"));
    ByteArrayOutputStream sink = new ByteArrayOutputStream();
    FeedbackRecorder feedback = new FeedbackRecorder();
    FeedbackFastaWriter writer = new FeedbackFastaWriter(feedback, "test", sink);
    SequenceStats stat = writer.getStatsRecorder();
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
    assertEquals(SINGLE_FASTA_OUT, sink.toString("UTF-8"));
  }

  private final String WEIGHTED_FASTA_IN = ">WEIGHTS 0.5 0.5 1.0 \n" +
      ">seq1\n" +
      "GDIFYPGYCPDVKPVNDFDLSAFAGAWHEIAK\n" +
      ">seq2\n" +
      "GDMFCPGYCPDVKPVGDFDLSAFAGAWHELAK\n" +
      ">seq3\n" +
      "QKVAGTWYSLAMAASDISLLDAQSAPLRVYVEELKPTPEGDLEILLQKW";

  private final String WEIGHTED_FASTA_OUT = ">WEIGHTS 0.5 0.5 1\n" +
      "\n" +
      ">seq1\n" +
      "GDIFYPGYCPDVKPVNDFDLSAFAGAWHEIAK\n" +
      "\n" +
      ">seq2\n" +
      "GDMFCPGYCPDVKPVGDFDLSAFAGAWHELAK\n" +
      "\n" +
      ">seq3\n" +
      "QKVAGTWYSLAMAASDISLLDAQSAPLRVYVEELKPTPEGDLEILLQKW\n";

  @Test
  public void testWeighedFasta() throws IOException, FastaException {
    InputStream source = new ByteArrayInputStream(WEIGHTED_FASTA_IN.getBytes("UTF-8"));
    ByteArrayOutputStream sink = new ByteArrayOutputStream();
    FeedbackRecorder feedback = new FeedbackRecorder();
    FeedbackFastaWriter writer = new FeedbackFastaWriter(feedback, "test", sink);
    SequenceStats stat = writer.getStatsRecorder();
    // now do the parsing
    FastaParser.parse(source, writer);
    // now test the outputs
    assertEquals(0, feedback.msgs.size());
    assertEquals(3l, stat.getSequenceCount());
    assertEquals(113l, stat.getTotalLength());
    assertEquals(32l, stat.getMinLength());
    assertEquals(49l, stat.getMaxLength());
    assertEquals(37.6667, stat.getAverageLength(), 0.001);
    assertEquals(9.81495457622364, stat.getStandardDeviationLength(), 1.0e-10);
    assertEquals(Alphabet.PROTEIN, stat.guessAlphabet());
    assertEquals(WEIGHTED_FASTA_OUT, sink.toString("UTF-8"));
  }

  private static class FeedbackRecorder implements FeedbackHandler {
    public List<String> msgs = new ArrayList<String>();
    public void whine(String msg) {
      msgs.add(msg);
    }
  }
}
