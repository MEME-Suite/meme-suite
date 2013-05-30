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
    private int currentNum;
    private int total;
    private int min;
    private int max;
    private Alphabet alphabet;
    private int[] version;
    private Deque<String> propertyStack;

    private static final Pattern pspmNamePattern = Pattern.compile(
        "^pspm(\\d+)$", Pattern.CASE_INSENSITIVE);
    private static final Pattern versionPattern  = Pattern.compile(
        "^\\s*MEME\\s+version\\s+(\\d+)(?:\\.(\\d+)(?:\\.(\\d+))?)?\\s*$");
    private static final Pattern motifWidthPattern = Pattern.compile(
        "\\sw\\s*=\\s*(\\d+(?:\\.\\d+)?)\\s");

    public HTMLMotifHandler() {
      super();
      this.stats = new RunningStat();
      this.currentNum = -1;
      this.version = new int[]{0, 0, 0};
    }

    private void htmlVersion(String value) {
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

    private void htmlAlphabet(String value) {
      value = value.trim();
      if (value.equals("ACGU")) {
        this.alphabet = Alphabet.RNA;
      } else if (value.equals("ACGT")) {
        this.alphabet = Alphabet.DNA;
      } else if (value.equals("ACDEFGHIKLMNPQRSTVWY")) {
        this.alphabet = Alphabet.PROTEIN;
      }
    }

    private void htmlPSPM(String value) {
      Matcher m = motifWidthPattern.matcher(value);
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
        this.htmlAlphabet(value);
      } else if ((m = this.pspmNamePattern.matcher(name)).matches()) {
        this.htmlPSPM(value);
      }
    }

    public MotifStat getStats() {
      if (this.version[0] < 4 || 
          (this.version[0] == 4 && this.version[1] < 3) ||
          (this.version[0] == 4 && this.version[1] == 3 && this.version[2] < 2)) {
        return null;
      }
      return new MotifStat(this.alphabet, (int)this.stats.getCount(), this.total,
          this.min, this.max, this.stats.getMean(),
          this.stats.getStandardDeviation());
    }

    public void jsonStartData(String name) {
      System.out.println("Start Data " + name);
    }

    public void jsonEndData() {
      System.out.println("End Data");
    }

    public void jsonStartObject() {
      System.out.println("Start Object");
    }

    public void jsonEndObject() {
      System.out.println("End Object");
    }

    public void jsonStartList() {
      System.out.println("Start List");
    }
    public void jsonEndList() {
      System.out.println("End List");
    }
    public void jsonStartProperty(String name) {
      System.out.println("Start Property " + name);
    }
    public void jsonEndProperty() {
      System.out.println("End Property");
    }
    public void jsonValue(Object value) {
      System.out.println("Value: " + value);
    }
    public void jsonError() {
      System.out.println("ERROR!");
    }
  }


  public static void main(String[] args) throws IOException {
    String file = "/home/james/meme_out2/meme.html";
    MotifStat stats = MotifValidator.validateAsHTML(new FileInputStream(file));
    if (stats != null) System.out.println(stats.toString());
  }
}
