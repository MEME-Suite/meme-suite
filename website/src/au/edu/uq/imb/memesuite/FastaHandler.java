package au.edu.uq.imb.memesuite;

public interface FastaHandler {
  public void startFasta() throws FastaException;
  public void endFasta() throws FastaException;
  public void startSequence() throws FastaException;
  public void endSequence() throws FastaException;
  public void identifier(char[] ch, int start, int length) throws FastaException;
  public void description(char[] ch, int start, int length) throws FastaException;
  public void sequence(char[] ch, int start, int length) throws FastaException;
  public void warning(FastaParseException e) throws FastaException;
  public void error(FastaParseException e) throws FastaException;
}
