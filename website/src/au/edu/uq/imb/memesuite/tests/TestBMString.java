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
  private static final int FUZZ_COUNT = 100;
  private static final int FUZZ_NEEDLE_MAX = 10;
  private static final int FUZZ_TARGET_MAX = 40;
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

  /*
   * This test exists because I had a bug that was causing an infinite loop
   * and this test case could trigger it.
   */
  @Test(timeout = 1000)
  public void infLoop() {
    String target = "ng is the content of meme.css */\n        body { background-color:white; font-size: 12px; font-family";
    BMString query = new BMString("</style", true);
    query.indexIn(target);
  }

  private static String toPrintableString(String str) {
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

  private static int findIndex(int searchOffset, String query, String target) {
    int index;
    index = target.indexOf(query, searchOffset);
    if (index == -1) {
      index = Math.max(searchOffset, target.length() - query.length() + 1);
      int end = (target.length() - index);
      for (; index < target.length(); ++index, --end) {
        if (target.endsWith(query.substring(0, end))) break;
      }
      index = -(index + 1);
    }
    return index;
  }

  @Test
  public void testFuzz() {
    Random rnd = new Random();
    StringBuilder buffer = new StringBuilder();
    for (int i = 0; i < FUZZ_COUNT; i++) {
      int needleLen = rnd.nextInt(FUZZ_NEEDLE_MAX);
      int targetLen = rnd.nextInt(FUZZ_TARGET_MAX);
      int searchOffset = rnd.nextInt(targetLen + 1);
      boolean ignoreCase = rnd.nextBoolean();
      // generate a random ASCII string as the needle
      for (int j = 0; j < needleLen; j++) {
        buffer.appendCodePoint(rnd.nextInt(128));
      }
      String needle = buffer.toString();
      buffer.setLength(0);
      // generate a random string as the target with bits of the needle thrown in
      for (int j = 0; j < targetLen;) {
        int genLen;
        if (needle.length() > 0 && rnd.nextBoolean()) {
          int start;
          if (rnd.nextInt(8) == 0) { // ensure that the full needle gets put in 1 out of 8 times
            start = 0;
            genLen = needle.length();
          } else { // otherwise a fragment of the needle
            genLen = rnd.nextInt(Math.min(targetLen - j, needle.length()));
            start = rnd.nextInt(needle.length() - genLen + 1);
          }
          buffer.append(needle.substring(start, start + genLen));
        } else {
          genLen = rnd.nextInt(targetLen - j) + 1;
          // generate random characters
          for (int k = 0; k < genLen; k++) {
            // mostly ASCII though 1 in 8 characters come from the full unicode range
            buffer.appendCodePoint(rnd.nextInt(8) == 0 ? rnd.nextInt(0x10FFFF) : rnd.nextInt(128));
          }
        }
        j += genLen;
      }
      // randomize the case of ASCII characters
      if (ignoreCase) {
        for (int j = 0; j < buffer.length(); j++) {
          char c = buffer.charAt(j);
          if (c >= 'A' && c <= 'Z') {
            if (rnd.nextBoolean()) buffer.setCharAt(j, Character.toLowerCase(c));
          } else if (c >= 'a' && c <= 'z') {
            if (rnd.nextBoolean()) buffer.setCharAt(j, Character.toUpperCase(c));
          }
        }
      }
      String haystack = buffer.toString();
      buffer.setLength(0);
      // calculate the correct answer
      int index = findIndex(searchOffset,
          ignoreCase ? needle.toLowerCase() : needle, 
          ignoreCase ? haystack.toLowerCase() : haystack);
      // now check that our code gets the same answer
      BMString query = new BMString(needle, ignoreCase);
      assertEquals(
          "BMString failed!" +
          "\nIgnorecase: " + (ignoreCase ? "true" : "false") + 
          "\nOffset: " + searchOffset + 
          "\nNeedle: " + toPrintableString(needle) + 
          "\nTarget: " + toPrintableString(haystack) + "\n",
          index, query.indexIn(haystack, searchOffset));
    }
  }
}
