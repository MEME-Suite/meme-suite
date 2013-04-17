package au.edu.uq.imb.memesuite;

import java.io.IOException;
import java.io.Reader;
import java.io.InputStream;
import java.io.InputStreamReader;

public class FastaParser {
  private FastaHandler fh;
  private Reader rd;
  // states
  private final ProcessStart STATE_START;
  private final ProcessName STATE_NAME;
  private final ProcessDescription STATE_DESCRIPTION;
  private final ProcessSequence STATE_SEQUENCE;
  // newline calculation
  private boolean prevNl;
  private boolean prevBegin;
  private char prevChar;
  // position in file
  private int line;
  private int column;
  // current state
  private FastaState state;

  protected FastaParser(Reader rd, FastaHandler fh) {
    this.fh = fh;
    this.rd = rd;
    this.STATE_START = new ProcessStart();
    this.STATE_NAME = new ProcessName();
    this.STATE_DESCRIPTION = new ProcessDescription();
    this.STATE_SEQUENCE = new ProcessSequence();
  }

  private void doParse() throws IOException, FastaException {
    char[] data = new char[100];
    int readCount;
    int offset;
    // setup so first character is at column 0 of line 0
    this.prevNl = true;
    this.prevBegin = false;
    this.prevChar = '\000';
    this.line = -1;
    this.column = 0; // this could be anything, it will be reset to zero
    // set the starting state
    this.fh.startFasta();
    this.state = this.STATE_START;
    while (true) {
      offset = 0;
      readCount = this.rd.read(data);
      if (readCount == -1) break;
      while (offset < readCount) {
        offset += this.state.process(data, offset, readCount - offset);
      }
    }
    if (this.state != this.STATE_START) this.fh.endSequence();
    this.fh.endFasta();
  }

  public static void parse(Reader rd, FastaHandler fh) throws IOException, FastaException {
    FastaParser fp = new FastaParser(rd, fh);
    fp.doParse();
  }

  private void updateColumn(char currChar) {
    boolean currNl = (currChar == '\r' || currChar == '\n');
    boolean currBegin = false;
    // see if the previous character was a newline
    if (this.prevNl) {
      // the previous character is a newline
      // see what the current character is
      if (!currNl) {
        // not a newline, so line is incremented by previous newline
        this.line++;
        this.column = 0;
      } else {
        // current character is a newline, so line is only increment if
        // the previous is an identical character or is not a newline beginning
        if (currChar == this.prevChar || !this.prevBegin) {
          this.line++;
          this.column = 0;
          // so by deduction the current character is a newline begining
          currBegin = true;
        }
      }
    } else {
      // previous character is not a newline so we can increment the column
      this.column++;
      if (currNl) {
        // so by deduction the current character is a newline begining
        currBegin = true;
      }
    }
    this.prevChar = currChar;
    this.prevNl = currNl;
    this.prevBegin = currBegin;
  }

  private interface FastaState {
    int process(char[] buffer, int start, int length) throws FastaException, IOException;
  }

  private class ProcessStart implements FastaState {
    private boolean errorCharsBeforeStart;
    public int process(char[] buffer, int start, int length) throws FastaException, IOException {
      if (buffer == null) throw new IllegalArgumentException("Buffer was not defined");
      if (start < 0 || start > buffer.length) throw new IllegalArgumentException("Bad start value");
      if (length < 0) throw new IllegalArgumentException("Bad length value");
      if ((start + length) > buffer.length) throw new IllegalArgumentException("Bad array range");
      int end = start + length;
      int i;
      for (i = start; i < end; i++) {
        FastaParser.this.updateColumn(buffer[i]);
        if (FastaParser.this.column == 0 && buffer[i] == '>') {
          // found the start of a sequence
          FastaParser.this.fh.startSequence();
          FastaParser.this.state = FastaParser.this.STATE_NAME;
          return i - start + 1;
        } else if (!Character.isWhitespace(buffer[i])) {
          // there shouldn't be anything but whitespace before the first sequence
          if (!this.errorCharsBeforeStart) {
            FastaParser.this.fh.error(new FastaParseException("Characters before sequence start."));
            this.errorCharsBeforeStart = true;
          }
        }
      }
      return length;
    }
  }

  private class ProcessName implements FastaState {
    public int process(char[] buffer, int start, int length) throws FastaException, IOException {
      if (buffer == null) throw new IllegalArgumentException("Buffer was not defined");
      if (start < 0 || start > buffer.length) throw new IllegalArgumentException("Bad start value");
      if (length < 0) throw new IllegalArgumentException("Bad length value");
      if ((start + length) > buffer.length) throw new IllegalArgumentException("Bad array range");
      int end = start + length;
      int i;
      for (i = start; i < end; i++) {
        FastaParser.this.updateColumn(buffer[i]);
        // look for the end of the name
        if (Character.isWhitespace(buffer[i])) {
          // pass the final bit of the name to the callback
          if (i > start) FastaParser.this.fh.identifier(buffer, start, i - start);
          if (FastaParser.this.prevNl) {
            FastaParser.this.state = FastaParser.this.STATE_SEQUENCE;
          } else {
            FastaParser.this.state = FastaParser.this.STATE_DESCRIPTION;
          }
          return i - start + 1;
        }
      }
      // did not find the end of the name so pass what we have to the callback
      if (length > 0) FastaParser.this.fh.identifier(buffer, start, length);
      return length;
    }
  }

  private class ProcessDescription implements FastaState {
    public int process(char[] buffer, int start, int length) throws FastaException, IOException {
      if (buffer == null) throw new IllegalArgumentException("Buffer was not defined");
      if (start < 0 || start > buffer.length) throw new IllegalArgumentException("Bad start value");
      if (length < 0) throw new IllegalArgumentException("Bad length value");
      if ((start + length) > buffer.length) throw new IllegalArgumentException("Bad array range");
      int end = start + length;
      int i;
      for (i = start; i < end; i++) {
        FastaParser.this.updateColumn(buffer[i]);
        if (FastaParser.this.prevNl) {
          if (i > start) FastaParser.this.fh.description(buffer, start, i - start);
          FastaParser.this.state = FastaParser.this.STATE_SEQUENCE;
          return i - start + 1;
        }
      }
      if (length > 0) FastaParser.this.fh.description(buffer, start, length);
      return length;
    }
  }

  private class ProcessSequence implements FastaState {
    private boolean errorUnsupportedChars = false;
    public int process(char[] buffer, int start, int length) throws FastaException, IOException {
      if (buffer == null) throw new IllegalArgumentException("Buffer was not defined");
      if (start < 0 || start > buffer.length) throw new IllegalArgumentException("Bad start value");
      if (length < 0) throw new IllegalArgumentException("Bad length value");
      if ((start + length) > buffer.length) throw new IllegalArgumentException("Bad array range");

      int end = start + length;
      int i;
      int segStart = -1;
      for (i = start; i < end; i++) {
        FastaParser.this.updateColumn(buffer[i]);
        char c = buffer[i];
        if (FastaParser.this.column == 0 && c == '>') {
          // end this sequence and start a new one.
          FastaParser.this.fh.endSequence();
          FastaParser.this.fh.startSequence();
          FastaParser.this.state = FastaParser.this.STATE_NAME;
          return i - start + 1;
        } else if (Character.isWhitespace(c)) {
          if (segStart != -1) {
            FastaParser.this.fh.sequence(buffer, segStart, i - segStart);
            segStart = -1;
          }
        } else if ((c >= 'a' && c <= 'z' && c != 'j') || 
            (c >= 'A' && c <= 'Z' && c != 'J') || 
            buffer[i] == '.' || buffer[i] == '-') {
          // sequence data
          if (segStart == -1) {
            segStart = i;
          }
        } else {
          // unsupported characters
          if (segStart != -1) {
            FastaParser.this.fh.sequence(buffer, segStart, i - segStart);
            segStart = -1;
          }
          if (!this.errorUnsupportedChars) {
            FastaParser.this.fh.error(new FastaParseException("Sequence data contains unsupported characters."));
            this.errorUnsupportedChars = true;
          }
        }
      }
      if (segStart != -1) {
        FastaParser.this.fh.sequence(buffer, segStart, length - (segStart - start));
      }
      return length;
    }
  }

}
