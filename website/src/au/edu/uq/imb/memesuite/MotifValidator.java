package au.edu.uq.imb.memesuite;

import java.io.*;
import java.util.*;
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
}
