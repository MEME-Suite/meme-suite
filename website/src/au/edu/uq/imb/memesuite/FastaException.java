package au.edu.uq.imb.memesuite;

public class FastaException extends Exception {
  public FastaException() {
    super();
  }

  public FastaException(String message) {
    super(message);
  }

  public FastaException(String message, Throwable cause) {
    super(message, cause);
  }

  public FastaException(Throwable cause) {
    super(cause);
  }
}

