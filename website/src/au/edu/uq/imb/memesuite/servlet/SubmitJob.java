package au.edu.uq.imb.memesuite.servlet;

import java.io.*;
import java.util.*;
import java.util.regex.*;

import javax.activation.DataHandler;
import javax.activation.DataSource;
import javax.servlet.*;
import javax.servlet.http.*;

import au.edu.uq.imb.memesuite.data.MemeSuiteProperties;
import au.edu.uq.imb.memesuite.data.SequenceDataSource;
import au.edu.uq.imb.memesuite.data.SequenceInfo;
import au.edu.uq.imb.memesuite.db.GomoDBList;
import au.edu.uq.imb.memesuite.db.MotifDBList;
import au.edu.uq.imb.memesuite.db.SequenceDB;
import au.edu.uq.imb.memesuite.db.SequenceDBList;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;
import au.edu.uq.imb.memesuite.servlet.util.FeedbackHandler;
import au.edu.uq.imb.memesuite.servlet.util.WebUtils;
import au.edu.uq.imb.memesuite.util.JsonWr;
import edu.sdsc.nbcr.opal.AppServicePortType;
import edu.sdsc.nbcr.opal.InputFileType;
import edu.sdsc.nbcr.opal.JobInputType;
import edu.sdsc.nbcr.opal.JobSubOutputType;

public abstract class SubmitJob<E extends SubmitJob.JobData> extends HttpServlet {
  private String serviceName;
  private HTMLTemplate tmplWhine;
  private HTMLTemplate tmplVerify;
  private AppServicePortType appServicePort;
  protected MemeSuiteProperties msp;
  protected HTMLTemplateCache cache;
  protected MotifDBList motifDBList;
  protected SequenceDBList sequenceDBList;
  protected GomoDBList gomoDBList;
  
  public abstract class JobData implements JsonWr.JsonValue {
    public abstract String getUserEmail();
    public abstract String getUserDescription();
    public abstract List<DataSource> getFileSources();
    public abstract String generateCommand();
    public abstract HTMLSub generateMessage();
    public abstract void cleanUp();
    public void jsonForFlag(JsonWr out, String fieldName, String fieldDesc,
        boolean value) throws IOException {
      out.startObject();
      out.property("type", "flag");
      out.property("name", fieldName);
      out.property("description", fieldDesc);
      out.property("value", value);
      out.endObject();
    }
  }

  public SubmitJob(String serviceName) {
    this.serviceName = serviceName;
  }

  /**
   * This pattern checks that a argument should pass through Opal ok.
   * Opal appears to split arguments based on spaces and ignore most
   * standard space escaping techniques like quotes or backslash escaping.
   * Sometimes Opal accepts the existence of brackets but it seems to depend on
   * the job manager and EBI's configuration breaks when you give it brackets.
   * I recommend using URL Encoding when there's a possibility that the input
   * data could contain spaces or other odd characters.
   */
  protected static Pattern validArg = Pattern.compile("^[^\\s\\(\\)]*$");

  /**
   * Append one or more arguments to a command string for passing to Opal.
   */
  protected static void addArgs(StringBuilder cmd, Object ... args) {
    for (Object objArg : args) {
      String arg = String.valueOf(objArg);
      if (!validArg.matcher(arg).matches()) {
        throw new IllegalArgumentException("Argument contains characters " +
            "that can't be passed to Opal (like spaces).");
      }
      if (cmd.length() > 0) cmd.append(" ");
      cmd.append(arg);
    }
  }

  protected static void setOptionalValue(HTMLSub target, String section, Object value) {
    if (value != null) {
      target.getSub(section).set("value", WebUtils.escapeHTML(String.valueOf(value)));
    } else {
      target.empty(section);
    }
  }

  protected static void setSequenceInfo(HTMLSub target, String section,
      SequenceInfo seq) {
    if (seq != null) {
      HTMLSub sect = target.getSub(section);
      if (sect.contains("name")) {
        if (seq instanceof SequenceDataSource) {
          sect.set("name", ((SequenceDataSource)seq).getName());
        } else if (seq instanceof SequenceDB) {
          sect.set("name", ((SequenceDB)seq).getListingName());
        }
      }
      if (sect.contains("alphabet")) sect.set("alphabet", seq.guessAlphabet().toString());
      if (sect.contains("count")) sect.set("count", seq.getSequenceCount());
      if (sect.contains("min")) sect.set("min", seq.getMinLength());
      if (sect.contains("max")) sect.set("max", seq.getMaxLength());
      if (sect.contains("average")) sect.set("average", seq.getAverageLength());
      if (sect.contains("total")) sect.set("total", seq.getTotalLength());
    } else {
      target.empty(section);
    }
  }

  @Override
  public void init() throws ServletException {
    // load the common templates
    ServletContext context = this.getServletContext();
    msp = (MemeSuiteProperties)context.getAttribute("au.edu.uq.imb.memesuite.config");
    if (msp == null) throw new ServletException("Failed to get MEME Suite properties");
    cache = (HTMLTemplateCache)context.getAttribute("au.edu.uq.imb.memesuite.cache");
    motifDBList = (MotifDBList)context.getAttribute("au.edu.uq.imb.memesuite.motifdb");
    sequenceDBList = (SequenceDBList)context.getAttribute("au.edu.uq.imb.memesuite.sequencedb");
    gomoDBList = (GomoDBList)context.getAttribute("au.edu.uq.imb.memesuite.gomodb");
    this.tmplWhine = cache.loadAndCache("/WEB-INF/templates/whine.tmpl");
    this.tmplVerify = cache.loadAndCache("/WEB-INF/templates/verify.tmpl");
    appServicePort = WebUtils.getOpal(msp, serviceName);
  }

  protected abstract void displayForm(HttpServletRequest request,
      HttpServletResponse response) throws IOException;
  protected abstract E checkParameters(FeedbackHandler feedback,
      HttpServletRequest request) throws  IOException, ServletException;

  protected void submitOpalJob(E data, HttpServletResponse response)
      throws ServletException, IOException {
    // launch job
    JobInputType in = new JobInputType();
    in.setArgList(data.generateCommand());

    //this line gives a warning and I have no idea why!
    @SuppressWarnings("unchecked")
    List<DataSource> sources = data.getFileSources();
    int fileCount = sources.size() + (data.getUserDescription() != null ? 1 : 0) + 1;
    InputFileType[] files = new InputFileType[fileCount];
    {
      int i;
      for (i = 0; i < sources.size(); i++) {
        DataSource src = sources.get(i);
        InputFileType file = new InputFileType();
        file.setAttachment(new DataHandler(src));
        file.setName(src.getName());
        files[i] = file;
      }
      if (data.getUserDescription() != null) {
        InputFileType file = new InputFileType();
        file.setContents(data.getUserDescription().getBytes("UTF-8"));
        file.setName("description");
        files[i++] = file;
      }
      {
        InputFileType file = new InputFileType();
        file.setContents(data.getUserEmail().getBytes("UTF-8"));
        file.setName("address_file");
        files[i] = file;
      }
    }
    in.setInputFile(files);

    // set up a non-blocking call
    JobSubOutputType subOut = this.appServicePort.launchJob(in);

    response.setContentType("text/html");
    HTMLSub verify = this.tmplVerify.toSub();
    verify.set("service", this.serviceName);
    verify.set("id", subOut.getJobID());
    StringWriter json = new StringWriter();
    JsonWr dataOut = new JsonWr(json, 6);
    Date now = new Date();
    Date expiry = new Date(now.getTime() + 7 * 24 * 60 * 60 * 1000);
    dataOut.begin();
    dataOut.property("service", this.serviceName);
    dataOut.property("id", subOut.getJobID());
    dataOut.property("program", this.serviceName);//TODO get program name
    dataOut.property("when", now.getTime());
    dataOut.property("expiry", expiry.getTime());
    if (data.getUserDescription() != null)
      dataOut.property("description", data.getUserDescription());
    dataOut.property("inputs", data);
    dataOut.end();
    verify.set("version", this.msp.getVersion());
    verify.set("data", json.toString());
    verify.output(response.getWriter());
  }

  @Override
  public void doGet(HttpServletRequest request, HttpServletResponse response)
      throws IOException, ServletException {
    this.displayForm(request, response);
  }

  @Override
  public void doPost(HttpServletRequest request, HttpServletResponse response) 
      throws IOException, ServletException {
    if (request.getParameter("search") != null) {
      SubmitJob.JobFeedback feedback = this.new JobFeedback();
      E data = checkParameters(feedback, request);
      try {
        if (!feedback.hasErrors()) {
          this.submitOpalJob(data, response);
        } else {
          feedback.displayErrors(response);
        }
      } finally {
        data.cleanUp();
      }
    } else {
      this.displayForm(request, response);
    }
  }

  public class JobFeedback implements FeedbackHandler {
    private HTMLTemplate tmplMessage;
    private List<HTMLSub> feedback;

    public JobFeedback() {
      this.tmplMessage = SubmitJob.this.tmplWhine.getSubtemplate("message");
      this.feedback = new ArrayList<HTMLSub>();
    }

    public void whine(String message) {
      feedback.add(this.tmplMessage.toSub().set("text", message));
    }

    public boolean hasErrors() {
      return !feedback.isEmpty(); 
    }

    public void displayErrors(HttpServletResponse response) throws IOException {
      response.setContentType("text/html");
      SubmitJob.this.tmplWhine.toSub().set("message", feedback).output(
          response.getWriter());
    }
  }
}

