package au.edu.uq.imb.memesuite;

import java.io.*;
import java.nio.charset.Charset;
import java.text.ParseException;
import java.util.*;
import java.util.regex.*;

/**
 * Reads from a template file and creates a tree of immutable HTMLTemplate
 * objects from which mutable HTMLSub objects can be instanced.
 *
 * The template syntax looks like this:
 * <!--{item}-->
 * Hello ${name}!
 * <!--{/item}-->
 *
 * Where "${name}" is shorthand for "<!--{name/}-->" which is shorthand for
 * "<!--{name}--><!--{/name}-->"
 *
 * Note that sub template names may not be repeated in the same template frame.
 *
 * To avoid parsing problems template names must not contain '{', '/' or '}'
 * though it is strongly suggested that you stick to alpha-numeric names.
 * 
 */
public final class HTMLTemplate {
  /** The complete original template data */
  private String data;
  /** A list of strings and HTMLTemplate objects in the order they must be output */
  private List<Object> parts;
  /** A lookup for all the sub templates */
  private Map<String,HTMLTemplate> subs;

  private HTMLTemplate() {
    this.data = "";
    this.parts = new LinkedList<Object>();
    this.subs = new TreeMap<String, HTMLTemplate>();
  }

  public HTMLTemplate(String data) throws ParseException {
    this.data = data;
    this.parts = new LinkedList<Object>();
    this.subs = new TreeMap<String,HTMLTemplate>();
    // parse the template
    List<SubPos> positions = new ArrayList<SubPos>();
    // find position indicators of different types
    Pattern subPosPattern2 = Pattern.compile("<!--\\{(/?)([^\\{\\}/]+)(/?)\\}-->");
    Matcher m;
    m = Pattern.compile("\\$\\{([^\\{\\}/]+)\\}").matcher(this.data);
    while (m.find()) {
      positions.add(new SubPos(m.group(1), m.regionStart(), m.regionEnd(), false, false));
    }
    m = Pattern.compile("<!--\\{(/?)([^\\{\\}/]+)(/?)\\}-->").matcher(this.data);
    while (m.find()) {
      boolean open = m.group(1).equals("/");
      boolean close = m.group(3).equals("/");
      if (open && close) {
        open = false;
        close = false;
      }
      positions.add(new SubPos(m.group(2), m.regionStart(), m.regionEnd(), open, close));
    }
    Collections.sort(positions);
    
    Deque<SubTemplate> stack = new LinkedList<SubTemplate>();
    HTMLTemplate current = this;
    int offset = 0;
    for (int i = 0; i < positions.size(); i++) {
      SubPos pos = positions.get(i);
      if (pos.open) {
        if (pos.start > offset) {
          current.parts.add(data.substring(offset, pos.start));
          offset = pos.end;
        }
        if (current.subs.containsKey(pos.name)) {
          throw new ParseException("Duplicate subtemplate name {" +
              pos.name + "}", pos.start);
        }
        SubTemplate sub = new SubTemplate(pos);
        stack.push(sub);
        current = sub.template;
      } else if (pos.close) {
        if (stack.isEmpty()) {
          throw new ParseException("Unmatched close subtemplate tag {" +
              pos.name + "}", pos.start);
        }
        SubTemplate sub = stack.pop();
        if (!sub.pos.name.equals(pos.name)) {
          throw new ParseException("Unexpected close subtemplate tag {" +
              pos.name + "} expected close for {" + sub.pos.name + "}" , pos.start);
        }
        sub.template.data = data.substring(sub.pos.end, pos.start);
        current = (stack.isEmpty() ? this : stack.peek().template);
        current.parts.add(sub.template);
        current.subs.put(sub.pos.name, sub.template);
      } else {
        if (pos.start > offset) {
          current.parts.add(data.substring(offset, pos.start));
          offset = pos.end;
        }
        if (current.subs.containsKey(pos.name)) {
          throw new ParseException("Duplicate subtemplate name {" +
              pos.name + "}", pos.start);
        }
        HTMLTemplate emptyTemplate = new HTMLTemplate();
        current.parts.add(emptyTemplate);
        current.subs.put(pos.name, emptyTemplate);
      }
    }
    if (!stack.isEmpty()) {
      SubTemplate unmatched = stack.peek();
      throw new ParseException("Unmatched open subtemplate tag {" + 
          unmatched.pos.name + "}", unmatched.pos.start);
    }
    if (offset < data.length()) {
      current.parts.add(data.substring(offset));
    }
  }

  public HTMLTemplate getSub(String name) {
    return subs.get(name);
  }

  public List<Object> getParts() {
    return Collections.unmodifiableList(this.parts);
  }

  /**
   * Loads the HTMLTemplate from the stream and closes the stream.
   */
  public static HTMLTemplate loadFromStream(InputStream stream) throws IOException, ParseException {
    Reader reader = null;
    try {
      Charset cs = Charset.forName("UTF-8");
      reader = new BufferedReader(new InputStreamReader(stream, cs));
      StringBuilder builder = new StringBuilder();
      char[] buffer = new char[100];
      int read;
      while ((read = reader.read(buffer, 0, buffer.length)) > 0) {
        builder.append(buffer, 0, read);
      }
      reader.close();
      reader = null;
      return new HTMLTemplate(builder.toString());
    } finally {
      if (reader != null) {
        try {
          reader.close();
        } catch (IOException e) {
          //ignore
        }
      }
      if (stream != null) {
        try {
          stream.close();
        } catch (IOException e) {
          //ignore
        }
      }
    }
  }

  /*
   * This keeps track of the location of a parsing tag
   */
  private static class SubPos implements Comparable<SubPos> {
    public final String name;
    public final int start;
    public final int end;
    public final boolean open;
    public final boolean close;
    public SubPos(String name, int start, int end, boolean open, boolean close) {
      this.name = name;
      this.start = start;
      this.end = end;
      this.open = open;
      this.close = close;
    }

    public int compareTo(SubPos other) {
      return this.start - other.start;
    }
  }

  /*
   * This keeps track of a template along with the location of
   * the tag that started it.
   */
  private static class SubTemplate {
    public final SubPos pos;
    public final HTMLTemplate template;

    public SubTemplate(SubPos pos) {
      this.pos = pos;
      this.template = new HTMLTemplate();
    }
  }
}
