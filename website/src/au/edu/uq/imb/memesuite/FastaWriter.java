package au.edu.uq.imb.memesuite;

import java.io.Flushable;
import java.io.Writer;
import java.io.IOException;
import java.nio.CharBuffer;
import java.text.NumberFormat;
import java.text.DecimalFormat;

public class FastaWriter implements FastaHandler {
  private FeedbackHandler feedback;
  private String description;
  private Writer out;
  private SequenceStat stats;
  private int lineLen;
  private int idLen;
  private int descLen;
  private boolean keepWeights;
  private NumberFormat weightFormat;
  // state information
  private boolean firstLine;
  private int outLineLen;
  private int outIdLen;
  private int outDescLen;

  public FastaWriter(FeedbackHandler feedback, String description,
      Writer output, int sequenceLineLength, int maximumIdentifierLength,
      int maximumDescriptionLength, boolean keepWeights, SequenceStat stats) {
    this.feedback = feedback;
    this.description = description;
    this.out = output;
    this.lineLen = sequenceLineLength;
    this.idLen = maximumIdentifierLength;
    this.descLen = maximumDescriptionLength;
    this.keepWeights = keepWeights;
    this.stats = stats;
    this.weightFormat = new DecimalFormat("#.###");
  }

  public void startFasta() { 
    this.firstLine = true;
  }

  public void startWeights() throws IOException {
    if (this.keepWeights) {
      if (!this.firstLine) this.out.write('\n');
      this.firstLine = false;
      this.out.write(">WEIGHTS");
    }
  }

  public void weight(double value) throws IOException {
    if (this.keepWeights) {
      this.out.write(' ');
      this.out.write(this.weightFormat.format(value));
    }
  }

  public void endWeights() throws IOException {
    if (this.keepWeights) {
      this.out.write('\n');
    }
  }

  public void startSequence() throws IOException { 
    if (!this.firstLine) this.out.write('\n');
    this.firstLine = false;
    this.out.write('>');
    this.outIdLen = 0;
    this.outDescLen = 0;
    this.outLineLen = 0;
  }
  
  public void identifier(char[] ch, int start, int length) throws IOException {
    if (ch == null) throw new IllegalArgumentException("Argument ch is null");
    if (start < 0 || start > ch.length) throw new IllegalArgumentException("Argument start invalid.");
    if (length < 0 || (start + length) > ch.length) throw new IllegalArgumentException("Argument length invalid.");
    int len = (this.idLen <= 0 ? length : Math.min(length, this.idLen - this.outIdLen));
    if (len > 0) {
      this.out.write(ch, start, len);
      this.outIdLen += len;
    }
  }

  public void description(char[] ch, int start, int length) throws IOException {
    if (ch == null) throw new IllegalArgumentException("Argument ch is null");
    if (start < 0 || start > ch.length) throw new IllegalArgumentException("Argument start invalid.");
    if (length < 0 || (start + length) > ch.length) throw new IllegalArgumentException("Argument length invalid.");
    if (this.outDescLen == 0 && length > 0) this.out.write(' ');
    int len = (this.descLen <= 0 ? length : Math.min(length, this.descLen - this.outDescLen));
    if (len > 0) {
      this.out.write(ch, start, len);
      this.outDescLen += len;
    }
  }

  public void sequence(char[] ch, int start, int length) throws IOException {
    if (ch == null) throw new IllegalArgumentException("Argument ch is null");
    if (start < 0 || start > ch.length) throw new IllegalArgumentException("Argument start invalid.");
    if (length < 0 || (start + length) > ch.length) throw new IllegalArgumentException("Argument length invalid.");
    if (this.stats != null) this.stats.addSeqPart(ch, start, length);
    while (length > 0) {
      if (this.outLineLen == 0) this.out.write('\n');
      int space = this.lineLen - this.outLineLen;
      if (length < space) {
        this.out.write(ch, start, length);
        this.outLineLen += length;
        start += length;
        length = 0;
      } else {
        this.out.write(ch, start, space);
        this.outLineLen = 0;
        start += space;
        length -= space;
      }
    }
  }

  public void endSequence() throws IOException {
    if (this.stats != null) this.stats.endSeq();
    this.out.write('\n');
  }

  public void endFasta() throws IOException { 
    if (this.out instanceof Flushable) {
      ((Flushable)this.out).flush();
    }
  }

  public void warning(FastaParseException e) {
    // ignore
  }

  public void error(FastaParseException e) {
    this.feedback.whine("FASTA format error in the " + this.description + ": " + e.getMessage());
  }
}
