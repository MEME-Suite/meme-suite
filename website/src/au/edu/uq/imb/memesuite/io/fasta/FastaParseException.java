package au.edu.uq.imb.memesuite.io.fasta;

public class FastaParseException extends FastaException {
  public FastaParseException() {
    super();
  }

  public FastaParseException(String message) {
    super(message);
  }

  public FastaParseException(String message, Throwable cause) {
    super(message, cause);
  }

  public FastaParseException(Throwable cause) {
    super(cause);
  }
}
