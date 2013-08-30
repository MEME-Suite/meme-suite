package au.edu.uq.imb.memesuite.servlet;

import java.io.*;
import java.net.MalformedURLException;
import java.net.URL;
import java.util.*;
import java.util.regex.*;

import javax.activation.DataHandler;
import javax.activation.DataSource;
import javax.servlet.*;
import javax.servlet.http.*;


// Opal related imports
import javax.xml.rpc.ServiceException;
import javax.xml.rpc.Stub;

import au.edu.uq.imb.memesuite.data.SequenceDataSource;
import au.edu.uq.imb.memesuite.data.SequenceInfo;
import au.edu.uq.imb.memesuite.db.SequenceDB;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;
import au.edu.uq.imb.memesuite.servlet.util.FeedbackHandler;
import au.edu.uq.imb.memesuite.servlet.util.WebUtils;
import org.apache.axis.client.AxisClient;
import org.apache.axis.SimpleTargetedChain;
import org.apache.axis.configuration.SimpleProvider;

import org.globus.axis.transport.HTTPSSender;
import org.globus.axis.util.Util;
import org.globus.axis.gsi.GSIConstants;
import org.globus.gsi.gssapi.auth.IdentityAuthorization;

import org.ietf.jgss.GSSCredential;
import org.ietf.jgss.GSSException;
import org.gridforum.jgss.ExtendedGSSManager;
import org.gridforum.jgss.ExtendedGSSCredential;

import edu.sdsc.nbcr.opal.AppServiceLocator;
import edu.sdsc.nbcr.opal.AppServicePortType;
import edu.sdsc.nbcr.opal.InputFileType;
import edu.sdsc.nbcr.opal.JobInputType;
import edu.sdsc.nbcr.opal.JobSubOutputType;
import edu.sdsc.nbcr.opal.StatusOutputType;

public abstract class SubmitJob<E> extends HttpServlet {
  private String serviceName;
  private HTMLTemplate tmplWhine;
  private HTMLTemplate tmplVerify;
  private AppServicePortType appServicePort;
  protected String version;
  protected URL serviceURL;
  protected URL statisticsURL;
  protected boolean httpsInUse;
  protected String serverDN;
  protected File bin;
  protected String contact;
  protected String devContact;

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
    for (int i = 0; i < args.length; i++) {
      String arg = String.valueOf(args[i]);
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
           //TODO this would make more sense if it was the listing name
          sect.set("name", ((SequenceDB)seq).getSequenceName());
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
    HTMLTemplateCache cache = (HTMLTemplateCache)this.getServletContext().
        getAttribute("au.edu.uq.imb.memesuite.cache");
    this.tmplWhine = cache.loadAndCache("/WEB-INF/templates/whine.tmpl");
    this.tmplVerify = cache.loadAndCache("/WEB-INF/templates/verify.tmpl");
    // load the properties file
    Properties config = new Properties();
    InputStream inStream = Thread.currentThread().getContextClassLoader().
        getResourceAsStream("MemeSuite.properties");
    if (inStream == null) {
      throw new ServletException("The properties file " +
        "\"MemeSuite.properties\" is required by this servlet but it " +
        "could not be found in the classpath.");
    }
    try {
      config.load(inStream);
    } catch (IOException e) {
      throw new ServletException(e);
    } catch (IllegalArgumentException e) {
      throw new ServletException(e);
    }
    // get the version property
    this.version = config.getProperty("version");
    if (this.version == null) {
      throw new ServletException("The MEME Suite version string is " +
        "required by this servlet. It should be listed in the file " +
        "\"MemeSuite.properties\".");
    }
    // get the services property
    String services = config.getProperty("site.services");
    if (services == null) {
      throw new ServletException("The URL to the MEME Suite services " +
        "is required by this servlet. It should be listed in the file " +
        "\"MemeSuite.properties\".");
    }
    // create a URL to the service
    try {
      this.serviceURL = new URL(services + (!services.endsWith("/") ? "/" : "")
          + this.serviceName + "_" + this.version);
    } catch (MalformedURLException e) {
      throw new ServletException("The service URL could not be constructed " +
        "from the provided parts.", e);
    }
    // check if the URL uses HTTPS
    this.httpsInUse = this.serviceURL.getProtocol().equalsIgnoreCase("https");
    // get the server DN property
    this.serverDN = config.getProperty("site.DN");
    if (this.httpsInUse && this.serverDN == null) {
      throw new ServletException("The server distinguished name (DN) " +
        "is required by this servlet to enable a secure connection. It " +
        "should be listed in the file \"MemeSuite.properties\" for the " +
        "entry \"serverDN\".");
    }
    // create a URL to the statistics
    try {
      this.statisticsURL = new URL(services + 
          (!services.endsWith("/") ? "/" : "") + 
          "../dashboard?command=statistics");
    } catch (MalformedURLException e) {
      throw new ServletException("The Opal statistics URL could not be " +
          "constructed from the provided parts.", e);
    }
    // get the contact property
    this.contact = config.getProperty("site.contact");
    if (this.contact == null) {
      throw new ServletException("The MEME Suite contact is " +
          "required by this servlet. It should be listed in the file " +
          "\"MemeSuite.properties\".");
    }
    // get the developer contact property
    this.devContact = config.getProperty("developer.contact");
    if (this.devContact == null) {
      throw new ServletException("The MEME Suite developer contact is " +
          "required by this servlet. It should be listed in the file " +
          "\"MemeSuite.properties\".");
    }
    // get the bin property
    String bin = config.getProperty("bin.dir");
    if (bin == null) {
      throw new ServletException("The MEME Suite bin folder is " +
          "required by this servlet. It should be listed in the file " +
          "\"MemeSuite.properties\".");
    }
    this.bin = new File(bin);
    // setup the Opal connection objects
    AppServiceLocator asl = new AppServiceLocator();
    if (this.httpsInUse) {
      SimpleProvider provider = new SimpleProvider();        
      SimpleTargetedChain c = new SimpleTargetedChain(new HTTPSSender());
      provider.deployTransport("https", c);
      asl.setEngine(new AxisClient(provider));
      Util.registerTransport();
    }
    try {
      this.appServicePort = asl.getAppServicePort(this.serviceURL);
    } catch (ServiceException e) {
      throw new ServletException(e);
    }
    if (this.httpsInUse) {
      // read credentials for the client
      String proxyPath = System.getProperty("X509_USER_PROXY");
      if (proxyPath == null) {
        throw new ServletException("Required system property X509_USER_PROXY not set");
      }
      RandomAccessFile in = null;
      byte[] data;
      try {
        in = new RandomAccessFile(proxyPath, "r");
        long length = in.length();
        if (length > Integer.MAX_VALUE) throw new IOException("File size >= 2 GB");
        data = new byte[(int)length];
        in.readFully(data);
        in.close();
      } catch (IOException e) {
        throw new ServletException("Failed to read X509_USER_PROXY configuration.", e); 
      } finally {
        WebUtils.closeQuietly(in);
      }
      
      GSSCredential proxy;
      ExtendedGSSManager manager = (ExtendedGSSManager) ExtendedGSSManager.getInstance();
      try {
        proxy = manager.createCredential(data,
            ExtendedGSSCredential.IMPEXP_OPAQUE, GSSCredential.DEFAULT_LIFETIME, 
            null, // use default mechanism - GSI
            GSSCredential.INITIATE_AND_ACCEPT);
      } catch (GSSException e) {
        throw new ServletException("Can't create proxy credentials.", e);
      }
      // set the GSI specific properties
      IdentityAuthorization auth = new IdentityAuthorization(this.serverDN);
      ((Stub) this.appServicePort)._setProperty(GSIConstants.GSI_AUTHORIZATION, auth);
      ((Stub) this.appServicePort)._setProperty(GSIConstants.GSI_CREDENTIALS, proxy);
    }
  }

  protected abstract void displayForm(HttpServletRequest request,
      HttpServletResponse response) throws IOException;
  protected abstract E checkParameters(FeedbackHandler feedback,
      HttpServletRequest request) throws  IOException, ServletException;
  protected abstract String getUserEmail(E data);
  protected abstract String getUserDescription(E data);
  protected abstract List<DataSource> getFileSources(E data);
  protected abstract String generateCommand(E data);
  protected abstract HTMLSub generateMessage(E data);
  protected abstract void cleanUp(E data);

  protected void submitOpalJob(HTMLSub msg, String email, String description,
      String cmd, List<DataSource> sources,
      HttpServletResponse response) throws ServletException, IOException {
    // launch job
    JobInputType in = new JobInputType();
    in.setArgList(cmd);

    if (sources.size() > 0 || description != null) {
      int fileCount = sources.size() + (description != null ? 1 : 0);
      InputFileType[] files = new InputFileType[fileCount];
      for (int i = 0; i < sources.size(); i++) {
        DataSource src = sources.get(i);
        InputFileType file = new InputFileType();
        file.setAttachment(new DataHandler(src));
        file.setName(src.getName());
        files[i] = file;
      }
      if (description != null) {
        InputFileType file = new InputFileType();
        file.setContents(description.getBytes("UTF-8"));
        file.setName("description");
        files[sources.size()] = file;
      }
      in.setInputFile(files);
    }

    // set up a non-blocking call
    JobSubOutputType subOut = this.appServicePort.launchJob(in);
    StatusOutputType status = subOut.getStatus();

    response.setContentType("text/html");
    HTMLSub verify = this.tmplVerify.toSub();
    verify.set("program", this.serviceName);
    verify.set("job_id", subOut.getJobID());
    verify.set("job_status_message", status.getMessage());
    verify.set("job_status_code", status.getCode());
    verify.set("job_url", status.getBaseURL().toString());
    verify.set("opal_status_url", statisticsURL.toString());
    verify.set("job_details", msg);
    verify.set("job_email", email);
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
          HTMLSub msg = this.generateMessage(data);
          String cmd = this.generateCommand(data);
          String email = this.getUserEmail(data);
          String description = this.getUserDescription(data);
          List<DataSource> sources = this.getFileSources(data);
          if (msg != null && cmd != null && email != null && sources != null) {
            this.submitOpalJob(msg, email, description, cmd, sources, response);
          } else if (msg != null) {
            // debug the verification message without submitting anything...
            HTMLSub verify = this.tmplVerify.toSub();
            verify.set("program", this.serviceName);
            verify.set("job_details", msg);
            verify.output(response.getWriter());
          }
        } else {
          feedback.displayErrors(response);
        }
      } finally {
      this.cleanUp(data);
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

