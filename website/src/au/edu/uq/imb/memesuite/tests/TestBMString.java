package au.edu.uq.imb.memesuite.tests;

import static org.junit.Assert.*;

import org.junit.Test;
import org.junit.Ignore;
import org.junit.runner.RunWith;
import org.junit.runners.JUnit4;

import au.edu.uq.imb.memesuite.BMString;

@RunWith(JUnit4.class)
public class TestBMString {
  public static final String TARGET1 = "The quick brown fox jumped over the lazy dog.";
  public static final String TARGET2 = "<html>\n  <head>\n    <title>A test " +
    "case --></title>\n  </head>\n  <body>\n    <h1>A test case</h1>\n" +
    "    <p>This is a paragraph of text! <!-- " +
    "Ignore all this stuff -> as it's in a comment -- Even normal HTML " +
    "<a href=\"www.google.com\">like this link</a> is ignored--> Look! " +
    "the paragraph continues.</p>\n  </body>\n</html>\n";


  @Test
  public void testEmptyString() {
    // ignore case false
    BMString query = new BMString("", false);
    assertEquals(0, query.indexIn(TARGET1));
    // ignore case true
    BMString query2 = new BMString("", true);
    assertEquals(0, query2.indexIn(TARGET1));
  }

  @Test
  public void testStartString() {
    BMString query = new BMString("The quick", false);
    assertEquals(0, query.indexIn(TARGET1));
  }

  @Test
  public void testMidString() {
    BMString query = new BMString("<P>", true);
    assertEquals(99, query.indexIn(TARGET2));
  }
}
