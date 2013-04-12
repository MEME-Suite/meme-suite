package au.edu.uq.imb.memesuite;

import java.io.Flushable;
import java.io.Writer;
import java.io.IOException;

public class FastaWritingHandler implements FastaHandler {
  private Writer out;
  private SequenceStat stats;
  private int lineLen;
  private int idLen;
  private int descLen;
  private boolean outSeqStart;
  private int outIdLen;
  private int outDescLen;
  private int outLineLen;
  private boolean firstSequence;

  public FastaWritingHandler(Writer output, int sequenceLineLength,
      int maximumIdentifierLength, int maximumDescriptionLength, SequenceStat stats) {
    this.out = output;
    this.lineLen = sequenceLineLength;
    this.idLen = maximumIdentifierLength;
    this.descLen = maximumDescriptionLength;
    this.stats = stats;
    this.firstSequence = true;
  }
  
  public void identifier(char[] ch, int start, int length) throws FastaException {
    if (ch == null) throw new IllegalArgumentException("Argument ch is null");
    if (start < 0 || start > ch.length) throw new IllegalArgumentException("Argument start invalid.");
    if (length < 0 || (start + length) > ch.length) throw new IllegalArgumentException("Argument length invalid.");
    try {
      int len = (this.idLen <= 0 ? length : Math.min(length, this.idLen - this.outIdLen));
      if (len > 0) {
        this.out.write(ch, start, len);
        this.outIdLen += len;
      }
    } catch (IOException e) {
      throw new FastaException(e);
    }
  }

  public void description(char[] ch, int start, int length) throws FastaException {
    if (ch == null) throw new IllegalArgumentException("Argument ch is null");
    if (start < 0 || start > ch.length) throw new IllegalArgumentException("Argument start invalid.");
    if (length < 0 || (start + length) > ch.length) throw new IllegalArgumentException("Argument length invalid.");
    try {
      if (this.outDescLen == 0 && length > 0) this.out.write(' ');
      int len = (this.descLen <= 0 ? length : Math.min(length, this.descLen - this.outDescLen));
      if (len > 0) {
        this.out.write(ch, start, len);
        this.outDescLen += len;
      }
    } catch (IOException e) {
      throw new FastaException(e);
    }
  }

  public void sequence(char[] ch, int start, int length) throws FastaException {
    if (ch == null) throw new IllegalArgumentException("Argument ch is null");
    if (start < 0 || start > ch.length) throw new IllegalArgumentException("Argument start invalid.");
    if (length < 0 || (start + length) > ch.length) throw new IllegalArgumentException("Argument length invalid.");
    if (this.stats != null) this.stats.addSeqPart(ch, start, length);
    try {
      if (!this.outSeqStart) {
        this.out.write('\n');
        this.outSeqStart = true;
      }
      while (length > 0) {
        int space = this.lineLen - this.outLineLen;
        if (length < space) {
          this.out.write(ch, start, length);
          this.outLineLen += length;
          start += length;
          length = 0;
        } else {
          this.out.write(ch, start, space);
          this.out.write('\n');
          this.outLineLen = 0;
          start += space;
          length -= space;
        }
      }
    } catch (IOException e) {
      throw new FastaException(e);
    }
  }

  public void warning(FastaParseException e) throws FastaException {
    // ignore
  }

  public void error(FastaParseException e) throws FastaException {
    throw e;
  }

  public void startSequence() throws FastaException { 
    try {
      if (!this.firstSequence) this.out.write('\n');
      this.firstSequence = false;
      this.out.write('>');
      this.outIdLen = 0;
      this.outDescLen = 0;
      this.outLineLen = 0;
      this.outSeqStart = false;
    } catch (IOException e) {
      throw new FastaException(e);
    }
  }

  public void endSequence() throws FastaException {
    if (this.stats != null) this.stats.endSeq();
    try {
      this.out.write('\n');
    } catch (IOException e) {
      throw new FastaException(e);
    }
  }

  // unused
  public void startFasta() throws FastaException { }
  public void endFasta() throws FastaException { 
    if (this.out instanceof Flushable) {
      try {
        ((Flushable)this.out).flush();
      } catch (IOException e) {
        throw new FastaException(e);
      }
    }
  }
}
