package au.edu.uq.imb.memesuite.io.fasta;

import java.io.IOException;

public interface FastaHandler {
  public void startFasta() throws FastaException, IOException;
  public void endFasta() throws FastaException, IOException;
  public void startWeights() throws FastaException, IOException;
  public void endWeights() throws FastaException, IOException;
  public void weight(double value)  throws FastaException, IOException;
  public void startSequence() throws FastaException, IOException;
  public void endSequence() throws FastaException, IOException;
  public void identifier(char[] ch, int start, int length) throws FastaException, IOException;
  public void description(char[] ch, int start, int length) throws FastaException, IOException;
  public void sequence(char[] ch, int start, int length) throws FastaException, IOException;
  public void warning(FastaParseException e) throws FastaException, IOException;
  public void error(FastaParseException e) throws FastaException, IOException;
}
