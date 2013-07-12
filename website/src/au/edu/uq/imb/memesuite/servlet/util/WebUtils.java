package au.edu.uq.imb.memesuite.servlet.util;

import au.edu.uq.imb.memesuite.servlet.util.helper.FeedbackFastaWriter;
import au.edu.uq.imb.memesuite.data.NamedFileDataSource;
import au.edu.uq.imb.memesuite.data.SequenceDataSource;
import au.edu.uq.imb.memesuite.data.SequenceStats;
import au.edu.uq.imb.memesuite.io.fasta.FastaException;
import au.edu.uq.imb.memesuite.io.fasta.FastaParser;
import au.edu.uq.imb.memesuite.util.FileCoord;

import java.io.*;

import java.nio.charset.MalformedInputException;

import java.text.NumberFormat;
import java.text.ParseException;

import java.util.Locale;
import java.util.Map;
import java.util.regex.Pattern;
import java.util.regex.Matcher;

import javax.servlet.ServletException;

import javax.servlet.http.HttpServletRequest;
import javax.servlet.http.Part;


public class WebUtils {
  /*
   * Email addresses are annoying complex as the local
   * component can be practically anything. For that reason
   * I've chosen to only check the host part. 
   *
   * Note that this does not support the IP address literal format for the
   * domain but surely no legitimate user would use that?
   *
   * From Wikipedia http://en.wikipedia.org/wiki/Email_address
   * The local part of the email address must be no more than 64 characters.
   * The domain part of the email address must be no more than 253 characters.
   * The total length must be no more than 254 characters.
   *
   * From Wikipedia http://en.wikipedia.org/wiki/Hostname
   * Host names are a series of labels concatenated with dots.
   * Each label must be between 1 and 63 characters long.
   * The entire host name has a maximum of 255 characters.
   * ASCII 'a' through 'z' (case insensitive) and digits '0' through '9' and the
   * hyphen '-' are the only allowed characters.
   * The labels may not begin or end with a hyphen.
   *
   * With the rise of Internationalized domain names we may have to change this
   * http://en.wikipedia.org/wiki/Internationalized_domain_name
   */
  private static Pattern emailSplit = Pattern.compile(
      "^.{1,64}@((?:[A-Za-z0-9](?:[A-Za-z0-9\\-]{0,61}[A-Za-z0-9])?\\.)+" + 
      "[A-Za-z0-9](?:[A-Za-z0-9\\-]{0,61}[A-Za-z0-9])?)$");
  
  /**
   * Close a Closable and ignore IO exceptions.
   * For use in finally blocks where Exceptions should be avoided.
   */
  public static void closeQuietly(Closeable resource) {
    try {
      if (resource != null) resource.close();
    } catch (IOException e) { 
      // ignore
    }
  }

  /**
   * Returns the filename of the Multipart post part or null if it can't be found.
   * @param part The part from the HTTP servlet request
   * @return The file name if avaliable
   */
  public static String getPartFilename(Part part) {
    for (String cd : part.getHeader("content-disposition").split(";")) {
      if (cd.trim().startsWith("filename")) {
        String filename = cd.substring(cd.indexOf('=') + 1).trim().replace("\"", "");
        return filename.substring(filename.lastIndexOf('/') + 1).substring(filename.lastIndexOf('\\') + 1); // MSIE fix.
      }
    }
    return null;
  }


  public static String escapeHTML(String text) {
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace("\"", "&quot;").replace("'", "&#39;");
  }

  /**
   * Reads the parameter and converts it to a boolean value.
   * @param request The servlet request object
   * @param param The get parameter or form field name in a posted form
   * @return <code>true</code> if the parameter value equals "1"
   */
  public static boolean paramBool(HttpServletRequest request, String param) {
    String boolStr = request.getParameter(param);
    return boolStr != null && boolStr.equals("1");
  }

  /**
   * Returns the parameter if it exists but otherwise throws a exception.
   * @param request The servlet request object
   * @param param The parameter to return
   * @return The value of the parameter
   * @throws ServletException If the parameter was not set
   */
  public static String paramRequire(HttpServletRequest request, String param)
      throws ServletException {
    String data = request.getParameter(param);
    if (data == null) throw new ServletException("Required parameter " + 
        param + " was not set.");
    return data;
  }

  /**
   * Returns the mapping of the parameters value if it is allowed but otherwise
   * throws a exception.
   * @param request The servlet request object
   * @param param The parameter to check
   * @param allowedValues The valid parameter values as keys with the value to
   * return as values
   * @return The mapping of the parameter value in the allowed values
   * @throws ServletException If the parameter is not set or it does not
   * map to any of the allowed values.
   */
  public static <V> V paramChoice(HttpServletRequest request, String param,
      Map<String,V> allowedValues) throws ServletException {
    String data = paramRequire(request, param);
    if (!allowedValues.containsKey(data)) {
      throw new ServletException("Parameter " + param + " had a value that " +
          "did not match any of the allowed values.");
    }
    return allowedValues.get(data);
  }

  /**
   * Returns the parameters value if it is allowed but otherwise
   * throws a exception.
   * @param request The servlet request object
   * @param param The parameter to check
   * @param allowedValues The valid parameter values
   * @return The mapping of the parameter value in the allowed values
   * @throws ServletException If the parameter is not set or it does not
   * map to any of the allowed values.
   */
  public static String paramChoice(HttpServletRequest request, String param,
      String ... allowedValues) throws ServletException {
    String data = paramRequire(request, param);
    for (int i = 0; i < allowedValues.length; i++) {
      if (allowedValues[i].equals(data)) return allowedValues[i];
    }
    throw new ServletException("Parameter " + param + " had a value that " +
        "did not match any of the allowed values.");
  }

  /**
   * Returns the email address.
   * If the parameters are not set then it throws a ServletException.
   * Otherwise it attempts to validate the email address by checking:
   *  - If the email address has content
   *  - If the email address matches the confirmation field
   *  - If the email address has a @ symbol followed by a host name
   *  - If the host name is found by a nslookup
   * @return The email address
   */
  public static String paramEmail(FeedbackHandler feedback,
      HttpServletRequest request, String paramEmail1, String paramEmail2) 
      throws ServletException {
    String email1 = paramRequire(request, paramEmail1).trim();
    String email2 = paramRequire(request, paramEmail2).trim();
    if (email1.isEmpty()) {
      feedback.whine("You must include a return email address to receive your results.");
    }
    if (!email1.equals(email2)) {
      feedback.whine("The return email address has different values for the input and confirmation fields.");
      return null;
    }
    if (email1.length() > 254) {
      feedback.whine("The return email address is longer than the standard allows.");
    }
    Matcher m = emailSplit.matcher(email1);
    if (!m.matches() || m.group(1).length() > 253) {
      feedback.whine("The return email address doesn't seem to contain a valid domain (everthing after the @).");
      return null;
    }
    String domain = m.group(1);
    // do a lookup on the host to check it exists
    boolean foundDomain = false;
    Pattern checkDomain = Pattern.compile("^" + domain.replace(".", "\\.") + 
        ".*\\s(mail exchanger|internet address)\\s=");
    ProcessBuilder pb = new ProcessBuilder("nslookup", "-q=mx", domain);
    pb.redirectErrorStream(true);
    try {
      Process ps = pb.start();
      BufferedReader in = null;
      try {
        in = new BufferedReader(new InputStreamReader(ps.getInputStream(), "UTF-8"));
        String line;
        while ((line = in.readLine()) != null) {
          if (checkDomain.matcher(line).find()) {
            foundDomain = true;
          }
        }
        in.close();
      } finally {
        closeQuietly(in);
      }
    } catch (IOException e) {
      throw new ServletException("Unable to lookup email domain", e);
    }
    if (!foundDomain) {
      feedback.whine(
        "There is an error in your return email address:<br>\n" +
        "&nbsp;&nbsp;&nbsp;&nbsp; <span style=\"font-family: monospace;\">"
        + escapeHTML(email1) + "</span><br>\n" +
        "It is possible that your email address is correct, in which case\n" +
        "the problem may be that your host is behind a firewall and\n" +
        "is consequently not found by the nslookup routines. Consult with\n" +
        "your systems people to see if you have an nslookup-visible email\n" +
        "address.");
      return null;
    }
    return email1;
  }

  /**
   * Returns the description or null.
   * @param request The servlet request object
   * @param param The parameter to read as a description
   * @throws ServletException If the parameter is not set
   * @return The description
   */
  public static String paramDescription(HttpServletRequest request,
      String param) throws ServletException {
    String description;
    description = paramRequire(request, param);
    if (description.matches("^\\s*$")) {
      // only whitespace, no point in including it
      description = null;
    }
    return description;
  }

  /**
   * Returns the parameter value converted to a number.
   * If the parameter is not set then it throws a ServletException.
   * If the parameter value is empty or just whitespace it returns the default
   * value.
   * If the parameter value is not a number or outside the prescribed bounds it
   * calls whine on the feedback handler with a descriptive error message and
   * returns a default value.
   * @param feedback A handler object for feedback intended for the end-user
   * @param request The servlet request object
   * @param param The parameter to read as a number
   * @param description A description of the parameter that identifies it to
   * the end-user
   * @param minValue The exclusive lower bound for the parameter value or null
   * if the value should not have a minimum
   * @param maxValue The maximum value for the parameter value or null if the
   * value should not have a maximum
   * @param defaultValue The value returned when the parameter can not be
   * converted into a number within the supplied bounds
   * @throws ServletException If the parameter is not set
   * @return The number
   */
  public static Double paramNumber(FeedbackHandler feedback, String description,
      HttpServletRequest request, String param,
      Double minValue, Double maxValue, Double defaultValue)
      throws ServletException {
    String data = paramRequire(request, param).trim();
    if (!data.isEmpty()) {
      try {
        double value = NumberFormat.getInstance(Locale.US).parse(data).doubleValue();
        if (minValue != null && value <= minValue) {
          feedback.whine("The " + description + " (" + value + ") must be &gt; " + minValue + ".");
        } else if (maxValue != null && value > maxValue) {
          feedback.whine("The " + description + " (" + value + ") must be &le; " + maxValue + ".");
        } else {
          return value;
        }
      } catch (ParseException e) {
        feedback.whine("The " + description + " must be a number.");
      }
    }
    return defaultValue;
  }

  /**
   * Returns the parameter value converted to a integer.
   * If the parameter is not set then it throws a ServletException.
   * If the parameter value is empty or just whitespace it returns the default
   * value.
   * If the parameter value is not a integer or outside the prescribed bounds it
   * calls whine on the feedback handler with a descriptive error message and
   * returns a default value.
   * @param feedback A handler object for feedback intended for the end-user
   * @param request The servlet request object
   * @param param The parameter to read as a number
   * @param description A description of the parameter that identifies it to
   * the end-user
   * @param minValue The minimum value for the parameter value or null if the
   * value should not have a minimum
   * @param maxValue The maximum value for the parameter value or null if the
   * value should not have a maximum
   * @param defaultValue The value returned when the parameter can not be
   * converted into a number within the supplied bounds
   * @throws ServletException If the parameter is not set
   * @return The number
   */
  public static Integer paramInteger(FeedbackHandler feedback, String description,
      HttpServletRequest request, String param,
      Integer minValue, Integer maxValue, Integer defaultValue)
      throws ServletException {
    String data = paramRequire(request, param).trim();
    if (!data.isEmpty()) {
      try {
        if (!data.matches("^\\s*[+-]?\\d+\\s*$")) throw new ParseException("Not an integer", 0);
        int value = NumberFormat.getIntegerInstance(Locale.US).parse(data).intValue();
        if (minValue != null && value < minValue) {
          feedback.whine("The " + description + " (" + value + ") must be &ge; " + minValue + ".");
        } else if (maxValue != null && value > maxValue) {
          feedback.whine("The " + description + " (" + value + ") must be &le; " + maxValue + ".");
        } else {
          return value;
        }
      } catch (ParseException e) {
        feedback.whine("The " + description + " must be an integer.");
      }
    }
    return defaultValue;
  }

  /**
   * Reads sequences from the end user, validates them, calculates statistics,
   * saves them locally and creates a datasource.
   * <b>Warning</b> - this will only work if you have setup the web.xml to
   * support multipart-config or used the <code>@MultipartConfig</code>
   * annotation on your servlet!
   * @param feedback A handler object for feedback intended for the end-user
   * @param description A description of the sequences which identify it to
   * the end-user
   * @param request The servlet request object
   * @param paramUsePasted A boolean parameter which sets the source
   * @param paramPasted A parameter which contains pasted sequence data
   * @param partFile A form part which contains a file of sequence data
   * @param name A name coordinated with all the other file names
   * @return A datasource with additional information about the contained
   * sequences or null if the sequences contain errors
   * @throws ServletException If needed data can't be accessed.
   */
  public static SequenceDataSource paramSequences(
      FeedbackHandler feedback, String description, HttpServletRequest request,
      String paramUsePasted, String paramPasted, String partFile,
      FileCoord.Name name, SequenceSpec spec) throws ServletException, IOException {
    Reader reader = null;
    Writer writer = null;
    File sequencesFile = null;
    boolean error = true;
    SequenceStats stats = new SequenceStats();
    try {
      // check if we should be using the pasted sequences
      if (paramBool(request, paramUsePasted)) {
        // get the reader from the pasted sequences and use the default name
        String pastedData = paramRequire(request, paramPasted);
        if (pastedData.length() == 0) {
          if (spec.isRequired()) {
            feedback.whine("No " + description + " provided.");
          }
          return null;
        }
        reader = new StringReader(pastedData);
      } else {
        // get the reader from the file part and use the file name if possible
        Part filePart = request.getPart(partFile);
        if (filePart == null || filePart.getSize() == 0) {
          if (spec.isRequired()) {
            feedback.whine("No " + description + " provided.");
          }
          return null;
        }
        name.setOriginalName(getPartFilename(filePart));
        reader = new BufferedReader(new InputStreamReader(filePart.getInputStream(), "UTF-8"));
      }
      sequencesFile = File.createTempFile("uploaded_sequences_", ".fa");
      writer = new BufferedWriter(new OutputStreamWriter(new FileOutputStream(sequencesFile), "UTF-8"));
      FeedbackFastaWriter handler = new FeedbackFastaWriter(
          feedback, description, writer, 100, 0, 0, spec.isWeightable(), stats);
      try {
        FastaParser.parse(reader, handler);
      } catch (MalformedInputException e) {
        feedback.whine("Bad encoding in the " + description + ": found byte sequence that is not valid UTF-8");
      } catch (FastaException e) {
        feedback.whine("FASTA format error in the " + description + ": " + e.getMessage());
      }
      writer.close();
      reader.close();
      error = false;
    } finally {
      closeQuietly(writer);
      closeQuietly(reader);
      if (error && sequencesFile != null) sequencesFile.delete();
    }
    // check the stats
    if (spec.getMinSeqs() > stats.getSequenceCount()) {
      feedback.whine("Too few sequences for " + description);
    } else if (spec.getMaxSeqs() != null && spec.getMaxSeqs() < stats.getSequenceCount()) {
      feedback.whine("Too many sequences for " + description);
    }
    if (spec.getMinLen() > stats.getMinLength()) {
      feedback.whine(
          "There are one or more sequences that are too short in the "
          + description);
    }
    if (spec.getMaxLen() != null && spec.getMaxLen() < stats.getMaxLength()) {
      feedback.whine(
          "There are one or more sequences that are too long in the "
          + description);
    }
    if (spec.getMaxTotal() != null && spec.getMaxTotal() < stats.getTotalLength()) {
      feedback.whine(
          "The combined length of all the sequences is to long in the "
          + description);
    }
    if (!spec.isAllowedAlphabet(stats.guessAlphabet())) {
      feedback.whine(
          "The alphabet of the sequences seems to be " + 
          stats.guessAlphabet() + " but it is not one of the allowed alphabets");
    }
    // create the return value
    return new SequenceDataSource(sequencesFile, name, stats);
  }

  /**
   * Reads a file from the end user saves it locally and creates a datasource.
   * <b>Warning</b> - this will only work if you have setup the web.xml to
   * support multipart-config or used the <code>@MultipartConfig</code>
   * annotation on your servlet!
   * @param request The servlet request object
   * @param partFile A form part which contains a file
   * @param name A name coordinated with all the other file names
   * @return A datasource or null if there are problems
   */
  public static NamedFileDataSource paramFile(HttpServletRequest request,
      String partFile, FileCoord.Name name) throws ServletException, IOException {
    InputStream in = null;
    OutputStream out = null;
    File file = null;
    boolean error = true;
    try {
      // get the reader from the file part and use the file name if possible
      Part filePart = request.getPart(partFile);
      if (filePart == null || filePart.getSize() == 0) {
        return null;
      }
      name.setOriginalName(getPartFilename(filePart));
      // copy to a temporary file
      in = filePart.getInputStream();
      file = File.createTempFile("uploaded_", ".tmp");
      out = new FileOutputStream(file);
      byte[] buffer = new byte[10240]; // 10KB
      int len;
      while ((len = in.read(buffer)) != -1) {
          out.write(buffer, 0, len);
      }
      out.close();
      in.close();
      error = false;
    } finally {
      closeQuietly(out);
      closeQuietly(in);
      if (error && file != null) file.delete();
    }
    return new NamedFileDataSource(file, name);
  }
}
