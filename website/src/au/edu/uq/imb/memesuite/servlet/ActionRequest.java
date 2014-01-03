package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.MemeSuiteProperties;
import au.edu.uq.imb.memesuite.servlet.util.WebUtils;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;

import javax.servlet.ServletContext;
import javax.servlet.ServletException;
import javax.servlet.http.HttpServlet;
import javax.servlet.http.HttpServletRequest;
import javax.servlet.http.HttpServletResponse;
import java.io.*;
import java.text.DateFormat;
import java.text.SimpleDateFormat;
import java.util.*;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import static au.edu.uq.imb.memesuite.servlet.ConfigurationLoader.CACHE_KEY;
import static au.edu.uq.imb.memesuite.servlet.ConfigurationLoader.CONFIG_KEY;


/**
 * Implementation of old meme_request.cgi script to maintain backwards
 * compatibility.
 */
public class ActionRequest extends HttpServlet {
  private static final int DEFAULT_BUFFER_SIZE = 10240; // 10KB.
  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.web");
  private MemeSuiteProperties msp;
  private HTMLTemplate tmplRequestRedirect;
  @Override
  public void init() throws ServletException {
    // load the common templates
    ServletContext context = this.getServletContext();
    msp = (MemeSuiteProperties)context.getAttribute(CONFIG_KEY);
    if (msp == null) throw new ServletException("Failed to get MEME Suite properties");
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute(CACHE_KEY);
    tmplRequestRedirect = cache.loadAndCache("/WEB-INF/templates/request_redirect.tmpl");
  }

  protected void showParameters(String error, HttpServletRequest req, HttpServletResponse resp)
      throws ServletException, IOException {
    String stars = "*******************************************************************************";
    String dashes = "-------------------------------------------------------------------------------";
    resp.setContentType("text/plain");
    PrintWriter out = resp.getWriter();
    out.println(error);
    Enumeration<String> paramNames = req.getParameterNames();
    while (paramNames.hasMoreElements()) {
      String paramName = paramNames.nextElement();
      String[] paramValues = req.getParameterValues(paramName);
      out.println(stars);
      out.println(paramName);
      for (String paramValue : paramValues) {
        out.println(dashes);
        out.println(paramValue);
      }
    }
    out.println(stars);
  }

  protected void appendMotif(HttpServletRequest req, int motifIndex, StringBuilder builder) {
    String name = req.getParameter("motifname" + motifIndex);
    String pspm = req.getParameter("pspm" + motifIndex);
    String pssm = req.getParameter("pssm" + motifIndex);
    builder.append("MOTIF ");
    if (name != null) { // MEME does not specify the name
      builder.append(name);
      builder.append(" DREME\n");
    } else { // So this must be MEME
      builder.append(motifIndex);
      builder.append(" MEME\n");
    }
    if (pspm != null) {
      builder.append(pspm);
      builder.append("\n");
    }
    if (pssm != null) {
      builder.append(pssm);
      builder.append("\n");
    }
  }

  protected String generateMotifs(HttpServletRequest req, String motif) throws ServletException, IOException {
    String alphabet = WebUtils.paramChoice(req, "alphabet", "ACGT", "ACDEFGHIKLMNPQRSTVWY");
    String strands = WebUtils.paramChoice(req, "strands", "+ -", "+", "both", "single", "none");
    String source = req.getParameter("bgsrc");
    String bg = WebUtils.paramRequire(req, "bgfreq");
    StringBuilder builder = new StringBuilder();
    builder.append("\nMEME version 4\n\n");
    builder.append("ALPHABET= ");
    builder.append(alphabet);
    builder.append("\n\n");
    if (alphabet.equals("ACGT")) {
      if (strands.equals("both") || strands.equals("+ -")) {
        builder.append("strands: + -\n\n");
      } else {
        builder.append("strands: +\n\n");
      }
    }
    builder.append("Background letter frequencies (from ");
    if (source != null) builder.append(source);
    builder.append("):\n");
    builder.append(bg);
    builder.append("\n\n");
    if (motif.equals("all")) {
      int nmotifs;
      try {
        nmotifs = Integer.parseInt(req.getParameter("nmotifs"), 10);
      } catch (NumberFormatException e) {
        throw new ServletException("Parameter nmotifs was not integer", e);
      } catch (NullPointerException e) {
        throw new ServletException("Parameter nmotifs was not set", e);
      }
      for (int i = 1; i <= nmotifs; i++) {
        appendMotif(req, i, builder);
      }
    } else {
      int motifIndex;
      try {
        motifIndex = Integer.parseInt(motif);
      } catch (NumberFormatException e) {
        throw new ServletException("Selected motif index was not an integer.", e);
      }
      appendMotif(req, motifIndex, builder);
    }
    return builder.toString();
  }

  protected void sendRequestRedirect(HttpServletResponse resp, String tool, String motifs) throws IOException {
    HTMLTemplate parameter = tmplRequestRedirect.getSubtemplate("parameter");
    HTMLSub out = tmplRequestRedirect.toSub();
    out.set("tool", tool);
    List<HTMLSub> parameters = new ArrayList<HTMLSub>();
    parameters.add(parameter.toSub().set("name", "embed_motifs").
        set("value", WebUtils.escapeHTML(motifs)));
    out.set("parameter", parameters);
    resp.setContentType("text/html");
    out.output(resp.getWriter());
  }

  protected String logoFinePrint(String program, boolean ssc) {
    StringBuilder sb = new StringBuilder();
    sb.append(program);
    if (ssc) {
      sb.append(" (with SSC) ");
    } else {
      sb.append(" (no SSC) ");
    }
    DateFormat dateFormat = new SimpleDateFormat("dd.MM.yyyy HH:mm");
    sb.append(dateFormat.format(new Date()));
    return sb.toString();
  }

  private void copyToStdOut(InputStream in) throws IOException {
    byte[] buffer = new byte[100];
    int read;
    try {
      while ((read = in.read(buffer)) != -1) {
        System.out.write(buffer, 0, read);
      }
      in.close(); in = null;
    } finally {
      if (in != null) { try { in.close(); } catch (IOException e) { /* ignore */ } }
    }
  }

  private void outputFile(HttpServletResponse resp, File file, String name, String type) throws IOException {
    resp.reset();
    resp.setBufferSize(DEFAULT_BUFFER_SIZE);
    resp.setContentType(type);
    resp.setHeader("Content-Length", String.valueOf(file.length()));
    resp.setHeader("Content-Disposition", "attachment; filename=\"" + name +"\"");
    // Prepare streams.
    BufferedInputStream input = null;
    BufferedOutputStream output = null;
    try {
      // Open streams.
      input = new BufferedInputStream(new FileInputStream(file), DEFAULT_BUFFER_SIZE);
      output = new BufferedOutputStream(resp.getOutputStream(), DEFAULT_BUFFER_SIZE);

      // Write file contents to response.
      byte[] buffer = new byte[DEFAULT_BUFFER_SIZE];
      int length;
      while ((length = input.read(buffer)) > 0) {
          output.write(buffer, 0, length);
      }
      output.close(); output = null;
      input.close(); input = null;
    } finally {
      if (output != null) {
        try {
          output.close();
        } catch (IOException e) { /* ignore */ }
      }
      if (input != null) {
        try {
          input.close();
        } catch (IOException e) { /* ignore */ }
      }
    }
  }

  /**
   * Convert a motif, or a pair of motifs, into a logo and send to the client.
   * @param resp the servlet response.
   * @param program the name of the program to put in the fine text.
   * @param motifs the motifs in MEME format.
   * @param id1 the position or id of the top motif in the logo.
   * @param rc1 should the top motif in the logo be reverse complemented.
   * @param label1 what label should be shown above the top motif in the logo.
   * @param id2 the position or id of the bottom motif in the logo (or null if no bottom motif).
   * @param rc2 should the bottom logo in the motif be reverse complemented.
   * @param label2 what label should be shown below the bottom motif in the logo
   * @param shift how far should the top motif be shifted relative to the bottom motif.
   * @param errbars should error bars be displayed.
   * @param ssc should small sample correction be applied?
   * @param png should a png or eps be output.
   * @param width optionally specify the width of the logo.
   * @param height optionally specify the height of the logo.
   * @throws IOException when a IO problem occurs.
   * @throws ServletException when a program problem occurs.
   */
  protected void sendLogo(HttpServletResponse resp, String program, String motifs,
      String id1, boolean rc1, String label1, String id2, boolean rc2, String label2,
      int shift, boolean errbars, boolean ssc, boolean png, Double width, Double height)
      throws IOException, ServletException {
    File motifFile = null, imgFile = null;
    try {
      // create input and output temporary files
      motifFile = File.createTempFile("motifs_", ".meme");
      motifFile.deleteOnExit();
      imgFile = File.createTempFile("logo_", (png ? ".png" : ".eps"));
      imgFile.deleteOnExit();
      // save the motif text to a temporary file
      BufferedWriter writer = null;
      try {
        writer = new BufferedWriter(new FileWriter(motifFile));
        writer.write(motifs);
        writer.close(); writer = null;
      } finally {
        if (writer != null) { try { writer.close(); } catch (IOException e) { /* ignore */ } }
      }
      List<String> cmd = new ArrayList<String>();
      // get the full path to ceqlogo
      File ceqlogoPath = new File(msp.getBinDir(), "ceqlogo");
      // set program name
      cmd.add(ceqlogoPath.toString());
      // set descriptive fine text
      cmd.add("-d"); cmd.add(logoFinePrint(program, ssc));
      // set the title to the label for the top motif
      if (label1 != null) { cmd.add("-t"); cmd.add(label1); }
      // set the x-axis label to the label for the bottom motif
      if (id2 != null && label2 != null) { cmd.add("-x"); cmd.add(label2); }
      // enable error bars
      if (errbars) cmd.add("-E");
      // enable ssc
      if (ssc) cmd.add("-S");
      // set the motif width
      if (width != null) { cmd.add("-w"); cmd.add(width.toString()); }
      // set the motif height
      if (height != null) { cmd.add("-h"); cmd.add(height.toString()); }
      // set the format
      if (png) { cmd.add("-f"); cmd.add("PNG"); }
      // preferentially select motifs by their position in the file
      cmd.add("-l");
      // set the input file
      cmd.add("-i"); cmd.add(motifFile.toString());
      // load the top motif
      cmd.add("-m"); cmd.add(id1);
      // reverse complement the top motif if requested
      if (rc1) cmd.add("-r");
      // shift the first motif if requested
      if (shift != 0) { cmd.add("-s"); cmd.add(Integer.toString(shift)); }
      // load the bottom motif
      if (id2 != null) {
        cmd.add("-m"); cmd.add(id2);
        // reverse complement the bottom motif if requested
        if (rc2) cmd.add("-r");
      }
      // set the output file
      cmd.add("-o"); cmd.add(imgFile.toString());
      // run ceqlogo
      ProcessBuilder pb = new ProcessBuilder(cmd);
      pb.redirectErrorStream(true);
      Process ceqlogo = pb.start();
      // send standard output to console
      copyToStdOut(ceqlogo.getInputStream());
      // the program should have finished but wait anyway
      try {
        ceqlogo.waitFor();
      } catch (InterruptedException e) {
        throw new ServletException(e);
      }
      if (ceqlogo.exitValue() != 0) {
        throw new ServletException("Ceqlogo returned non-zero exit status");
      }
      outputFile(resp, imgFile, "logo." + (png ? "png" : "eps"),
          (png ? "image/png" : "application/postscript"));
    } finally {
      if (motifFile != null) {
        if (!motifFile.delete()) logger.log(Level.WARNING, "Failed to delete " + motifFile);
      }
      if (imgFile != null) {
        if (!imgFile.delete()) logger.log(Level.WARNING, "Failed to delete " + imgFile);
      }
    }
  }

  /**
   * Get a string parameter if it has been passed otherwise return a default value.
   * @param req the servlet request.
   * @param name the parameter name.
   * @param whichMotif the motif position or null/empty string if unneeded.
   * @param defaultValue the default value to return when missing.
   * @return the parameter or the default value when it is missing.
   */
  protected String strParam(HttpServletRequest req, String name,
      String whichMotif, String defaultValue) {
    String param = null;
    if (whichMotif != null && !whichMotif.isEmpty()) {
      param = req.getParameter(name + "_" + whichMotif);
    }
    if (param == null) param = req.getParameter(name);
    if (param == null) param = defaultValue;
    return param;
  }

  /**
   * Get a boolean parameter if it has been passed otherwise return a default value.
   * @param req the servlet request.
   * @param name the parameter name.
   * @param whichMotif the motif position or null/empty string if unneeded.
   * @param defaultValue the default value to return when missing.
   * @return the parameter converted to a boolean if it is present,
   * otherwise the default value.
   */
  protected boolean boolParam(HttpServletRequest req, String name,
      String whichMotif, boolean defaultValue) {
    return Boolean.parseBoolean(strParam(req, name, whichMotif, Boolean.toString(defaultValue)));
  }

  /**
   * Get a number parameter if it has been passed otherwise return null.
   * @param req the servlet request.
   * @param name the parameter name.
   * @param whichMotif the motif position or null/empty string if unneeded.
   * @return the parameter converted to a number if it is both present and
   * valid, otherwise null.
   */
  protected Double numParam(HttpServletRequest req, String name, String whichMotif) {
    String param = strParam(req, name, whichMotif, "");
    Pattern numStrPat =  Pattern.compile("^\\s*(\\d+(?:\\.\\d+)?)\\s*$");
    Matcher numStrMat = numStrPat.matcher(param);
    if (numStrMat.matches()) {
      try {
        return Double.valueOf(numStrMat.group(1));
      } catch (NumberFormatException e) {
        return null;
      }
    } else {
      return null;
    }
  }

  /**
   * Require a parameter and check that it matches a pattern
   * @param req the servlet request.
   * @param name the parameter name.
   * @param pattern the pattern the parameter name must match or null if any allowed.
   * @return the parameter.
   * @throws ValidationException
   */
  protected String validParam(HttpServletRequest req, String name, String pattern) throws ValidationException {
    String param;
    param = req.getParameter(name);
    if (param == null) throw new ValidationException("Required parameter " + name + " is not set.");
    if (pattern != null && !param.matches(pattern))
      throw new ValidationException("Parameter " + name + " does not pass validation.");
    return param;
  }

  protected void tomtomLogoRequest(HttpServletRequest req,
      HttpServletResponse resp) throws ServletException, IOException {
    final String numRe = "[+-]?\\d+\\.?\\d*(?:[eE][+-]?\\d+)?";
    final String bgRe = "^" + numRe + " " + numRe + " " + numRe + " " + numRe + "$";
    try {
      String version = validParam(req, "version", "^\\d+(?:\\.\\d+(?:\\.\\d+)?)?$");
      String[] bgfq = validParam(req, "background", bgRe).split("\\s");

      // target motif parameters
      String targetId = validParam(req, "target_id", "^\\S+$");
      String targetName = req.getParameter("target_name");
      if (targetName == null) {
        Matcher matcher = Pattern.compile("^t_\\d+_(\\S+)$").matcher(targetId);
        if (matcher.matches()) {
          targetName = matcher.group(1);
        } else {
          targetName = targetId;
        }
      }
      int targetLength = Integer.parseInt(validParam(req, "target_length", "^\\d+$"), 10);
      String targetPspm = validParam(req, "target_pspm", null);
      boolean targetRevComp = validParam(req, "target_rc", "^[01]$").equals("1");

      // query motif parameters
      String queryId = validParam(req, "query_id", "^\\S+$");
      String queryName = req.getParameter("query_name");
      if (queryName == null) {
        Matcher matcher = Pattern.compile("^q_(\\S+)$").matcher(queryId);
        if (matcher.matches()) {
          queryName = matcher.group(1);
        } else {
          queryName = queryId;
        }
      }
      int queryLength = Integer.parseInt(validParam(req, "query_length", "^\\d+$"), 10);
      String queryPspm = validParam(req, "query_pspm", null);
      int queryOffset = Integer.parseInt(validParam(req, "query_offset", "^-?\\d+$"), 10);

      // user selected parameters
      boolean png = validParam(req, "image_type", "^(png|eps)$").equals("png");
      boolean errbars = validParam(req, "error_bars", "^[01]$").equals("1");
      boolean ssc = validParam(req, "small_sample_correction", "^[01]$").equals("1");
      boolean flip = validParam(req, "flip", "^[01]$").equals("1");
      Double width = numParam(req, "image_width", null);
      Double height = numParam(req, "image_height", null);

      // calculate derived values
      int shift = (flip ? (queryLength + queryOffset) - targetLength : -queryOffset);
      StringBuilder motifs = new StringBuilder();
      motifs.append("MEME version "); motifs.append(version); motifs.append("\n");
      motifs.append("ALPHABET= ACGT\n");
      motifs.append("strands: + -\n");
      motifs.append("Background letter frequencies (from an unknown source):\n");
      motifs.append(String.format("A %s C %s G %s T %s\n", bgfq[0], bgfq[1], bgfq[2], bgfq[3]));
      motifs.append("MOTIF 1\n");
      motifs.append(targetPspm); motifs.append("\n\n");
      motifs.append("MOTIF 2\n");
      motifs.append(queryPspm);

      // send the logo image
      sendLogo(resp,"TOMTOM", motifs.toString(),
          "1", (flip != targetRevComp), targetName,
          "2", flip, queryName,
          shift, errbars, ssc, png, width, height);

    } catch (ValidationException e) {
      showParameters(e.getMessage(), req, resp);
    }
  }

  protected void dispatchRequest(HttpServletRequest req, HttpServletResponse resp) throws ServletException, IOException {
    String program = req.getParameter("program");
    String whichMotif = req.getParameter("motif");
    if (program == null && "logo".equals(req.getParameter("mode"))) {
      // this looks like a Tomtom motif alignment logo request! Handle it separately...
      tomtomLogoRequest(req, resp);
      return;
    }
    if (program == null || whichMotif == null) {
      // search for the program name and action from the name of the submit button
      // as in old MEME output.
      Pattern buttonNameRe = Pattern.compile("^do_(MAST|FIMO|GOMO|BLOCKS|TOMTOM|LOGO)_(all|\\d+)$");
      Enumeration<String> paramNames = req.getParameterNames();
      while (paramNames.hasMoreElements()) {
        String paramName = paramNames.nextElement();
        Matcher matcher = buttonNameRe.matcher(paramName);
        if (matcher.matches()) {
          program = matcher.group(1);
          whichMotif = matcher.group(2);
          break;
        }
      }
      if (program == null || whichMotif == null) {
        showParameters("Unable to determine program and motif selection", req, resp);
        return;
      }
    }
    String motifs =  generateMotifs(req, whichMotif);
    if (program.equals("MAST")) {
      sendRequestRedirect(resp, "mast", motifs);
    } else if (program.equals("FIMO")) {
      sendRequestRedirect(resp, "fimo", motifs);
    } else if (program.equals("GOMO")) {
      sendRequestRedirect(resp, "gomo", motifs);
    } else if (program.equals("TOMTOM")) {
      sendRequestRedirect(resp, "tomtom", motifs);
    } else if (program.equals("SPAMO")) {
      sendRequestRedirect(resp, "spamo", motifs);
    } else if (program.equals("BLOCKS")) {
      showParameters("Submitting to Blocks is not implemented!", req, resp);
    } else if (program.equals("LOGO")) {
      boolean ssc = boolParam(req, "logossc", whichMotif, false);
      boolean png = strParam(req, "logoformat", whichMotif, "png").equals("png");
      boolean rc = boolParam(req, "logorc", whichMotif, false);
      Double width = numParam(req, "logowidth", whichMotif);
      Double height = numParam(req, "logoheight", whichMotif);
      sendLogo(resp, "MEME", motifs,
          "1", rc, null,
          null, false, null,
          0, ssc, ssc, png, width, height);
    } else {
      showParameters("Program not recognised", req, resp);
    }
  }

  @Override
  protected void doPost(HttpServletRequest req,
      HttpServletResponse resp) throws ServletException, IOException {
    dispatchRequest(req, resp);
  }

  @Override
  protected void doGet(HttpServletRequest req,
      HttpServletResponse resp) throws ServletException, IOException {
    dispatchRequest(req, resp);
  }

  private static class ValidationException extends Exception {
    private ValidationException(String message) {
      super(message);
    }
  }
}
