package au.edu.uq.imb.memesuite.servlet.util.helper;

import au.edu.uq.imb.memesuite.data.SequenceStats;
import au.edu.uq.imb.memesuite.io.fasta.FastaParseException;
import au.edu.uq.imb.memesuite.io.fasta.FastaWriter;
import au.edu.uq.imb.memesuite.servlet.util.FeedbackHandler;

import java.io.Writer;

public class FeedbackFastaWriter extends FastaWriter {
  private FeedbackHandler feedback;
  private String description;

  public FeedbackFastaWriter(FeedbackHandler feedback, String description,
      Writer output, int sequenceLineLength, int maximumIdentifierLength,
      int maximumDescriptionLength, boolean keepWeights, SequenceStats stats) {
    super(output, sequenceLineLength, maximumIdentifierLength, maximumDescriptionLength, keepWeights, stats);
    this.feedback = feedback;
    this.description = description;
  }

  @Override
  public void error(FastaParseException e) {
    this.feedback.whine("FASTA format error in the " + this.description + ": " + e.getMessage());
  }
}
