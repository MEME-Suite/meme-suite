package au.edu.uq.imb.memesuite;

import java.io.*;
import java.util.*;
import java.util.regex.*;
import javax.xml.parsers.*;
import org.xml.sax.*;
import org.xml.sax.helpers.DefaultHandler;

public class MotifValidator {

  protected MotifValidator() {

  }

  public static MotifStat validateAsXML(InputStream in) throws IOException {
    SAXParserFactory factory;
    SAXParser saxParser;
    try {
      factory = SAXParserFactory.newInstance();
      saxParser = factory.newSAXParser();
    } catch (SAXException e) {
      throw new Error("Unexpected exception", e);
    } catch (javax.xml.parsers.ParserConfigurationException e) {
      throw new Error("Unexpected exception", e);
    }
    XMLMotifHandler handler = new XMLMotifHandler();
    try {
      saxParser.parse(in, handler);
    } catch (SAXException e) {
      return null;
    }
    return handler.getStats();
  }

  protected static class XMLMotifHandler extends DefaultHandler {
    private RunningStat stats;
    private int total;
    private int min;
    private int max;
    private Deque<String> elementStack;
    private boolean isMemeFile;
    private boolean isDremeFile;
    private Alphabet alphabet;

    public XMLMotifHandler() {
      this.stats = new RunningStat();
      this.total = 0;
      this.min = 0;
      this.max = 0;
      this.elementStack = new ArrayDeque<String>();
      this.alphabet = null;
    }

    public void startElement(String uri, String localName, String qName, Attributes attributes) throws SAXException {
      if (elementStack.size() == 0) {
        if (qName.equals("MEME")) {
          isMemeFile = true;
        } else if (qName.equals("dreme")) {
          isDremeFile = true;
        } else {
          throw new SAXException("Expected a MEME or DREME XML file."); 
        }
      } else if (isMemeFile) { // MEME XML file
        if (elementStack.size() == 2) {
          if (qName.equals("alphabet")) {
            if (attributes.getValue("id").equals("nucleotide")) {
              this.alphabet = Alphabet.DNA;
            } else {
              this.alphabet = Alphabet.PROTEIN;
            }
          } else if (qName.equals("motif")) {
            int motifCols;
            try {
              motifCols = Integer.parseInt(attributes.getValue("width"));
            } catch (NumberFormatException e) {
              throw new SAXException("Expected width to be a number.", e);
            }
            if (this.stats.getCount() == 0) {
              this.min = motifCols;
              this.max = motifCols;
            } else {
              if (this.min > motifCols) this.min = motifCols;
              if (this.max < motifCols) this.max = motifCols;
            }
            this.total += motifCols;
            this.stats.update((double)motifCols);
          }
        }
      } else if (isDremeFile) { // DREME XML file
        if (elementStack.size() == 2) {
          if (qName.equals("background")) {
            if (attributes.getValue("type").equals("dna")) {
              this.alphabet = Alphabet.DNA;
            } else {
              this.alphabet = Alphabet.RNA;
            }
          } else if (qName.equals("motif")) {
            int motifCols;
            try {
              motifCols = Integer.parseInt(attributes.getValue("length"));
            } catch (NumberFormatException e) {
              throw new SAXException("Expected length to be a number.", e);
            }
            if (this.stats.getCount() == 0) {
              this.min = motifCols;
              this.max = motifCols;
            } else {
              if (this.min > motifCols) this.min = motifCols;
              if (this.max < motifCols) this.max = motifCols;
            }
            this.total += motifCols;
            this.stats.update((double)motifCols);
          }
        }
      }
      elementStack.addFirst(qName);
    }
    
    public void endElement(String uri, String localName, String qName) throws SAXException {
      String expect = elementStack.removeFirst();
      if (!qName.equals(expect)) {
        throw new SAXException("Expected element: " + expect);
      }
    }

    public void warning(SAXParseException e) throws SAXException {
      throw e;
    }

    public void error(SAXParseException e) throws SAXException {
      throw e;
    }

    public MotifStat getStats() {
      return new MotifStat(this.alphabet, (int)this.stats.getCount(), this.total,
          this.min, this.max, this.stats.getMean(),
          this.stats.getStandardDeviation());
    }
  }

  public static MotifStat validateAsHTML(InputStream in) throws IOException {
    HTMLMotifHandler handler = new HTMLMotifHandler();
    HTMLData.parse(in, handler);
    return handler.getStats();
  }

  protected static class HTMLMotifHandler extends HTMLData.HDataHandlerAdapter {
    private RunningStat stats;
    private int total;
    private int min;
    private int max;
    private Alphabet alphabet;
    private int[] version;
    private Deque<String> propertyStack;
    private boolean error;

    private static final Pattern pspmNamePattern = Pattern.compile(
        "^pspm(\\d+)$", Pattern.CASE_INSENSITIVE);
    private static final Pattern verLinePattern = Pattern.compile(
            "^\\s*MEME\\s+version\\s+(\\d+(?:\\.\\d+){0,2})\\s*$");
    private static final Pattern versionPattern  = Pattern.compile(
        "^(\\d+)(?:\\.(\\d+)(?:\\.(\\d+))?)?$");
    private static final Pattern motifWidthPattern = Pattern.compile(
        "\\sw\\s*=\\s*(\\d+(?:\\.\\d+)?)\\s");

    public HTMLMotifHandler() {
      this.stats = new RunningStat();
      this.total = 0;
      this.min = 0;
      this.max = 0;
      this.alphabet = null;
      this.version = new int[]{0, 0, 0};
      this.propertyStack = new ArrayDeque<String>();
      this.error = false;
    }

    private void setVersion(String value) {
      Matcher m = versionPattern.matcher(value);
      if (m.matches()) {
        this.version[0] = Integer.parseInt(m.group(1));
        if (m.group(2) != null && m.group(2).length() > 0) {
          this.version[1] = Integer.parseInt(m.group(2));
        } else {
          this.version[1] = 0;
        }
        if (m.group(3) != null && m.group(3).length() > 0) {
          this.version[2] = Integer.parseInt(m.group(3));
        } else {
          this.version[2] = 0;
        }
      }
    }

    private void setAlphabet(String value) {
      value = value.trim();
      if (value.equals("ACGU")) {
        this.alphabet = Alphabet.RNA;
      } else if (value.equals("ACGT")) {
        this.alphabet = Alphabet.DNA;
      } else if (value.equals("ACDEFGHIKLMNPQRSTVWY")) {
        this.alphabet = Alphabet.PROTEIN;
      }
    }

    private void updateMotifStats(int motifCols) {
      if (this.stats.getCount() == 0) {
        this.min = motifCols;
        this.max = motifCols;
      } else {
        if (this.min > motifCols) this.min = motifCols;
        if (this.max < motifCols) this.max = motifCols;
      }
      this.total += motifCols;
      this.stats.update((double)motifCols);
    }
    
    private void htmlVersion(String value) {
      Matcher m = verLinePattern.matcher(value);
      if (m.matches()) this.setVersion(m.group(1));
    }

    private void htmlPSPM(String value) {
      Matcher m = motifWidthPattern.matcher(value);
      if (m.find()) {
        this.updateMotifStats(Integer.parseInt(m.group(1)));
      }
    }

    public void htmlHiddenData(String name, String value) {
      if (name == null) throw new NullPointerException("Attribute name is null");
      if (value == null) throw new NullPointerException("Attribute value is null");
      Matcher m;
      // other fields that are not checked for below are:
      // strands, bgfreq, name, combinedblock, nmotifs
      // motifname#, motifblock#, pssm#, BLOCKS#
      if ("version".equalsIgnoreCase(name)) {
        this.htmlVersion(value);
      } else if ("alphabet".equalsIgnoreCase(name)) {
        this.setAlphabet(value);
      } else if ((m = this.pspmNamePattern.matcher(name)).matches()) {
        this.htmlPSPM(value);
      }
    }

    public void jsonStartProperty(String name) {
      this.propertyStack.addFirst(name);
    }

    public void jsonEndProperty() {
      this.propertyStack.removeFirst();
    }

    private boolean isProperty(String ... stack) {
      if (this.propertyStack.size() != stack.length) return false;
      Iterator<String> iter = this.propertyStack.iterator();
      for (int i = 0; i < stack.length; i++) {
        if (!stack[i].equalsIgnoreCase(iter.next())) return false;
      }
      return true;
    }

    public void jsonValue(Object value) {
      if (isProperty("version")) {
        if (value instanceof String) this.setVersion((String)value);
      } else if (isProperty("symbols", "alphabet")) {
        if (value instanceof String) this.setAlphabet((String)value);
      } else if (isProperty("len", "motifs")) {
        if (value instanceof Number) this.updateMotifStats(((Number)value).intValue());
      }
    }

    public void jsonError() {
      this.error = true;
    }

    public MotifStat getStats() {
      if (this.error || this.version[0] < 4 || 
          (this.version[0] == 4 && this.version[1] < 3) ||
          (this.version[0] == 4 && this.version[1] == 3 && this.version[2] < 2)) {
        return null;
      }
      return new MotifStat(this.alphabet, (int)this.stats.getCount(), this.total,
          this.min, this.max, this.stats.getMean(),
          this.stats.getStandardDeviation());
    }
  }

  public static MotifStat validateAsText(InputStream inStream) throws IOException {
    TextMotifParser parser = new TextMotifParser(); 
    BufferedReader in = null;
    try {
      in = new BufferedReader(new InputStreamReader(inStream, "UTF-8"));
      String line;
      while ((line = in.readLine()) != null) {
        parser.update(line);
      }
      in.close();
      in = null;
    } finally {
      if (in != null) {
        try {
          in.close();
        } catch(IOException e) {}// ignore
      }
    }
    return parser.getStats();
  }

  private static class TextMotifParser {
    private RunningStat stats;
    private int total;
    private int min;
    private int max;
    private Alphabet alphabet;
    private int[] version;
    private int stage;

    private static final Pattern verLineRe = Pattern.compile(
        "^\\s*MEME\\s+version\\s+(\\d+)(?:\\.(\\d+)(?:\\.(\\d+))?)?");
    private static final Pattern alphabetRe = Pattern.compile(
        "^\\s*ALPHABET\\s*=\\s*(\\S+)");
    private static final Pattern motifWidthRe = Pattern.compile(
        "^\\s*letter-probability\\s+matrix:.*\\s+w\\s*=\\s+(\\d+)");

    public TextMotifParser() {
      this.stats = new RunningStat();
      this.total = 0;
      this.min = 0;
      this.max = 0;
      this.alphabet = null;
      this.version = new int[]{0, 0, 0};
      this.stage = 0;
    }

    public void update(String line) {
      Matcher m;
      switch (this.stage) {
        case 0:
          m = verLineRe.matcher(line);
          if (m.find()) {
            this.version[0] = Integer.parseInt(m.group(1));
            if (m.group(2) != null && m.group(2).length() > 0) {
              this.version[1] = Integer.parseInt(m.group(2));
            } else {
              this.version[1] = 0;
            }
            if (m.group(3) != null && m.group(3).length() > 0) {
              this.version[2] = Integer.parseInt(m.group(3));
            } else {
              this.version[2] = 0;
            }
            this.stage = 1;
          }
          break;
        case 1:
          m = alphabetRe.matcher(line);
          if (m.find()) {
            String alphStr = m.group(1);
            if (alphStr.equals("ACGU")) {
              this.alphabet = Alphabet.RNA;
            } else if (alphStr.equals("ACGT")) {
              this.alphabet = Alphabet.DNA;
            } else if (alphStr.equals("ACDEFGHIKLMNPQRSTVWY")) {
              this.alphabet = Alphabet.PROTEIN;
            }
            this.stage = 2;
          }
          break;
        case 2:
          m = motifWidthRe.matcher(line);
          if (m.find()) {
            int motifCols = Integer.parseInt(m.group(1)); 
            if (this.stats.getCount() == 0) {
              this.min = motifCols;
              this.max = motifCols;
            } else {
              if (this.min > motifCols) this.min = motifCols;
              if (this.max < motifCols) this.max = motifCols;
            }
            this.total += motifCols;
            this.stats.update((double)motifCols);
          }
          break;
      }
    }
    
    public MotifStat getStats() {
      if (this.version[0] == 0 || this.alphabet == null) return null;
      return new MotifStat(this.alphabet, (int)this.stats.getCount(), this.total,
          this.min, this.max, this.stats.getMean(),
          this.stats.getStandardDeviation());
    }
  }

  public static MotifStat validate(File file) throws IOException {
    MotifStat stat;
    stat = validateAsHTML(new FileInputStream(file));
    if (stat != null) return stat;
    stat = validateAsXML(new FileInputStream(file));
    if (stat != null) return stat;
    stat = validateAsText(new FileInputStream(file));
    return stat;
  }
}
