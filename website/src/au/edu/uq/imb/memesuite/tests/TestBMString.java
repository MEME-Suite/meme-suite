package au.edu.uq.imb.memesuite.tests;

import static org.junit.Assert.*;

import org.junit.Test;
import org.junit.Ignore;
import org.junit.runner.RunWith;
import org.junit.runners.JUnit4;

import au.edu.uq.imb.memesuite.BMString;

import java.util.Random;

@RunWith(JUnit4.class)
public class TestBMString {
  private static final int FUZZ_COUNT = 20;
  private static final int FUZZ_PREFIX_MAX = 10;
  private static final int FUZZ_NEEDLE_MAX = 10;
  private static final int FUZZ_SUFFIX_MAX = 10;
  public static final String TARGET2 = "<html>\n  <head>\n    <title>A test " +
    "case --></title>\n  </head>\n  <body>\n    <h1>A test case</h1>\n" +
    "    <p>This is a paragraph of text! <!-- " +
    "Ignore all this stuff -> as it's in a comment -- Even normal HTML " +
    "<a href=\"www.google.com\">like this link</a> is ignored--> Look! " +
    "the paragraph continues.</p>\n  </body>\n</html>\n";


  @Test
  public void testEmptyString() {
    String target = "abcdefg";
    // ignore case false
    BMString query = new BMString("", false);
    assertEquals(0, query.indexIn(target));
    // ignore case true
    BMString query2 = new BMString("", true);
    assertEquals(0, query2.indexIn(target));
  }

  @Test
  public void testStartString() {
    String target = "The quick brown fox jumped over the lazy dog.";
    BMString query = new BMString("The quick", false);
    assertEquals(0, query.indexIn(target));
  }

  @Test
  public void testPartial() {
    String target = "This searches a cut off";
    BMString query = new BMString("cut off statment.", false);
    assertEquals(-17, query.indexIn(target));
  }

  @Test
  public void testPartial2() {
    String target = "short";
    BMString query = new BMString("short query", false);
    assertEquals(-1, query.indexIn(target));
  }

  @Test
  public void testMidString() {
    BMString query = new BMString("<P>", true);
    assertEquals(99, query.indexIn(TARGET2));
  }

  private String toPrintableString(String str) {
    StringBuilder out = new StringBuilder();
    for (char c : str.toCharArray()) {
      if (c >= '!' && c <= '~') {
        out.append(c);
      } else {
        out.append("[" + Integer.toHexString(c) + "]");
      }
      out.append(" ");
    }
    if (str.length() > 0) out.setLength(out.length() - 1);
    return out.toString();
  }

  @Test
  public void testFuzz() {
    Random rnd = new Random();
    StringBuilder target = new StringBuilder();
    for (int i = 0; i < FUZZ_COUNT; i++) {
      int prefixLen = rnd.nextInt(FUZZ_PREFIX_MAX);
      int needleLen = rnd.nextInt(FUZZ_NEEDLE_MAX);
      int suffixLen = rnd.nextInt(FUZZ_SUFFIX_MAX + needleLen) - needleLen;
      int searchOffset = rnd.nextInt(prefixLen + 1);
      boolean ignoreCase = rnd.nextBoolean();
      // generate a random prefix
      for (int j = 0; j < prefixLen; j++) {
        // mostly ASCII though 1 in 8 characters come from the full unicode range
        target.appendCodePoint(rnd.nextInt(8) == 0 ? rnd.nextInt(0x10FFFF) : rnd.nextInt(128));
      }
      prefixLen = target.length();
      // generate a random ASCII string
      for (int j = 0; j < needleLen; j++) {
        target.appendCodePoint(rnd.nextInt(128));
      }
      String needle = target.substring(prefixLen);
      BMString query = new BMString(needle, ignoreCase);
      // add or remove a suffix
      if (suffixLen < 0) {
        target.setLength(prefixLen + needleLen + suffixLen);
      } else {
        for (int j = 0; j < suffixLen; j++) {
          // mostly ASCII though 1 in 8 characters come from the full unicode range
          target.appendCodePoint(rnd.nextInt(8) == 0 ? rnd.nextInt(0x10FFFF) : rnd.nextInt(128));
        }
      }
      // calculate the correct answer
      int index = target.toString().indexOf(needle, searchOffset);
      // randomize the case of ASCII characters
      if (ignoreCase) {
        for (int j = 0; j < target.length(); j++) {
          char c = target.charAt(j);
          if (c >= 'A' && c <= 'Z') {
            if (rnd.nextBoolean()) target.setCharAt(j, Character.toLowerCase(c));
          } else if (c >= 'a' && c <= 'z') {
            if (rnd.nextBoolean()) target.setCharAt(j, Character.toUpperCase(c));
          }
        }
      }
      if (index < 0) index = -(prefixLen + 1);
      // now check that our code gets the same answer
      assertEquals(
          "BMString failed!" +
          "\nIgnorecase: " + (ignoreCase ? "true" : "false") + 
          "\nOffset: " + searchOffset + 
          "\nNeedle: " + toPrintableString(needle) + 
          "\nTarget: " + toPrintableString(target.toString()) + "\n",
          index, query.indexIn(target.toString(), searchOffset));
      target.setLength(0);
    }
  }
}
