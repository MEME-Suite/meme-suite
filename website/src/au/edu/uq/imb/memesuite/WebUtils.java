package au.edu.uq.imb.memesuite;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.Closeable;
import java.io.File;
import java.io.FileOutputStream;
import java.io.InputStreamReader;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.io.Reader;
import java.io.StringReader;
import java.io.Writer;

import java.text.NumberFormat;
import java.text.ParseException;

import java.util.Locale;
import java.util.Map;

import javax.servlet.ServletException;

import javax.servlet.http.HttpServletRequest;
import javax.servlet.http.Part;


public class WebUtils {
  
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
   * @param minValue The minimum value for the parameter value or null if the
   * value should not have a minimum
   * @param maxValue The maximum value for the parameter value or null if the
   * value should not have a maximum
   * @param defaultValue The value returned when the parameter can not be
   * converted into a number within the supplied bounds
   * @throws ServletException If the parameter is not set
   */
  public static Double paramNumber(FeedbackHandler feedback,
      HttpServletRequest request, String param, String description,
      Double minValue, Double maxValue, Double defaultValue)
      throws ServletException {
    String data = paramRequire(request, param).trim();
    if (!data.isEmpty()) {
      try {
        double value = NumberFormat.getInstance(Locale.US).parse(data).doubleValue();
        if (minValue != null && value <= minValue.doubleValue()) {
          feedback.whine("The " + description + " (" + value + ") must be &gt; " + minValue + ".");
        } else if (maxValue != null && value > maxValue.doubleValue()) {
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
   */
  public static Long paramInteger(FeedbackHandler feedback,
      HttpServletRequest request, String param, String description,
      Long minValue, Long maxValue, Long defaultValue)
      throws ServletException {
    String data = paramRequire(request, param).trim();
    if (!data.isEmpty()) {
      try {
        if (!data.matches("^\\s*[+-]?\\d+\\s*$")) throw new ParseException("Not an integer", 0);
        long value = NumberFormat.getIntegerInstance(Locale.US).parse(data).longValue();
        if (minValue != null && value <= minValue.longValue()) {
          feedback.whine("The " + description + " (" + value + ") must be &gt; " + minValue + ".");
        } else if (maxValue != null && value > maxValue.longValue()) {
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
   * @param request The servlet request object
   * @param description A description of the sequences which identify it to
   * the end-user
   * @param defaultFileName A file name to use when the sequences are pasted or
   * the original file name is not suitable
   * @param paramUsePasted A boolean parameter which sets the source
   * @param paramPastedData A parameter which contains pasted sequence data
   * @param partFileData A form part which contains a file of sequence data
   * @return A datasource with additional information about the contained
   * sequences or null if the sequences contain errors
   * @throws ServletException If needed data can't be accessed.
   */
  public static SequenceDataSource paramSequences(FeedbackHandler feedback,
      HttpServletRequest request, String description, String defaultFileName,
      String paramUsePasted, String paramPastedData, String partFileData) 
      throws ServletException, IOException, FastaException {
    Reader reader = null;
    Writer writer = null;
    String originalName = null;
    File sequencesFile = null;
    boolean failed = false;
    SequenceStat stats = new SequenceStat();
    try {
      // check if we should be using the pasted sequences
      if (paramBool(request, paramUsePasted)) {
        // get the reader from the pasted sequences and use the default name
        reader = new StringReader(paramRequire(request, paramPastedData));
      } else {
        // get the reader from the file part and use the file name if possible
        Part filePart = request.getPart(partFileData);
        if (filePart == null) {
          feedback.whine("No file was provided for the " + description + ".");
          return null;
        }
        originalName = getPartFilename(filePart);
        reader = new BufferedReader(new InputStreamReader(filePart.getInputStream(), "UTF-8"));
      }
      sequencesFile = File.createTempFile("uploaded_sequences_", ".fa");
      writer = new BufferedWriter(new OutputStreamWriter(new FileOutputStream(sequencesFile), "UTF-8"));
      FastaParser.parse(reader, new FastaWritingHandler(writer, 100, 0, 0, stats));
      writer.close();
      reader.close();
    } catch (FastaException e) {
      failed = true;
      throw e;
    } catch (IOException e) {
      failed = true;
      throw e;
    } catch (RuntimeException e) {
      failed = true;
      throw e;
    } finally {
      closeQuietly(writer);
      if (failed && sequencesFile != null) sequencesFile.delete();
      closeQuietly(reader);
    }
    // create the return value
    return new SequenceDataSource(sequencesFile, originalName, defaultFileName, stats);
  }

}
