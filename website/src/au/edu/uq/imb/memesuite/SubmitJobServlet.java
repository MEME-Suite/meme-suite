package au.edu.uq.imb.memesuite;

import java.io.*;
import java.net.MalformedURLException;
import java.net.URL;
import java.text.ParseException;
import java.util.*;

import javax.servlet.*;
import javax.servlet.http.*;

public abstract class SubmitJobServlet extends HttpServlet {
  private String serviceName;
  protected String version;
  protected URL serviceURL;
  protected boolean httpsInUse;
  protected File bin;
  protected String contact;
  protected String devContact;
  protected HTMLTemplate tmplWhine;

  public SubmitJobServlet(String serviceName) {
    this.serviceName = serviceName;
  }

  @Override
  public void init() throws ServletException {
    // load the properties file
    Properties config = new Properties();
    InputStream inStream = Thread.currentThread().getContextClassLoader().getResourceAsStream("MemeSuite.properties");
    if (inStream == null) {
      throw new UnavailableException("The properties file " +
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
      throw new UnavailableException("The MEME Suite version string is " +
        "required by this servlet. It should be listed in the file " +
        "\"MemeSuite.properties\".");
    }
    // get the services property
    String services = config.getProperty("services");
    if (services == null) {
      throw new UnavailableException("The URL to the MEME Suite services " +
        "is required by this servlet. It should be listed in the file " +
        "\"MemeSuite.properties\".");
    }
    // create a URL to the service
    try {
      this.serviceURL = new URL(new URL(services), this.serviceName + "_" + this.version);
    } catch (MalformedURLException e) {
      throw new ServletException("The service URL could not be constructed " +
        "from the provided parts.", e);
    }
    // check if the URL uses HTTPS
    this.httpsInUse = this.serviceURL.getProtocol().equalsIgnoreCase("https");
    // get the bin property
    String bin = config.getProperty("bin");
    if (bin == null) {
      throw new UnavailableException("The MEME Suite bin folder is " +
          "required by this servlet. It should be listed in the file " +
          "\"MemeSuite.properties\".");
    }
    this.bin = new File(bin);
    // get the contact property
    this.contact = config.getProperty("contact");
    if (this.contact == null) {
      throw new UnavailableException("The MEME SUite contact is " +
          "required by this servlet. It should be listed in the file " +
          "\"MemeSuite.properties\".");
    }
    // get the developer contact property
    this.devContact = config.getProperty("dev_contact");
    if (this.devContact == null) {
      throw new UnavailableException("The MEME Suite developer contact is " +
          "required by this servlet. It should be listed in the file " +
          "\"MemeSuite.properties\".");
    }
    // load the whine template
    try {
      this.tmplWhine = HTMLTemplate.load(this.getServletContext().getResourceAsStream(
            "/WEB-INF/templates/whine.tmpl"));
    } catch (IOException e) {
      throw new ServletException("Unable to read template file", e);
    } catch (ParseException e) {
      throw new ServletException("Template file contains errors.", e);
    }
  }

  private void submitOpalJob() {
    //TODO
    /*
    AppServiceLocator asl = new AppServiceLocator();
    if (this.httpsInUse) {
      SimpleProvider provider = new SimpleProvider();        
      SimpleTargetedChain c = new SimpleTargetedChain(new HTTPSSender());
      provider.deployTransport("https", c);
      asl.setEngine(new AxisClient(provider));
      Util.registerTransport();
    }
    AppServicePortType appServicePort = asl.getAppServicePort(this.serviceURL);

    // read credentials for the client
    GSSCredential proxy = null;
    if (this.httpsInUse) {
      String proxyPath = System.getProperty("X509_USER_PROXY");
      if (proxyPath == null) {
        throw new UnavailableException("Required system property X509_USER_PROXY not set");
      }
      File f = new File(proxyPath);
      byte [] data = new byte[(int) f.length()];
      FileInputStream in = new FileInputStream(f);
      in.read(data);
      in.close();
      
      ExtendedGSSManager manager = (ExtendedGSSManager) ExtendedGSSManager.getInstance();
      proxy = manager.createCredential(data,
          ExtendedGSSCredential.IMPEXP_OPAQUE, GSSCredential.DEFAULT_LIFETIME, 
          null, // use default mechanism - GSI
          GSSCredential.INITIATE_AND_ACCEPT);
    }

    // set the GSI specific properties
    IdentityAuthorization auth = new IdentityAuthorization(serverDN);
    if (this.httpsInUse) {
      ((Stub) appServicePort)._setProperty(GSIConstants.GSI_AUTHORIZATION, auth);
      ((Stub) appServicePort)._setProperty(GSIConstants.GSI_CREDENTIALS, proxy);
    }

    // launch job
    JobInputType in = new JobInputType();
    in.setArgList(cmdArgs);

    // initialize list of files
    List<InputFileType> inputFiles = new ArrayList<InputFileType>();


    // get list of input urls
//    String[] inputURLs = line.getOptionValues("u");
//    if (inputURLs != null) {
//        for (int i = 0; i < inputURLs.length; i++) {
//            String address = inputURLs[i];
//            int lastSlashIndex = address.lastIndexOf('/');
//            String fileName = null;
//            if ((lastSlashIndex >= 0) &&
//                (lastSlashIndex < address.length() - 1)) {
//                fileName = address.substring(lastSlashIndex + 1);
//            } else {
//                System.err.println("Could not figure out local file name for " +
//                                   address);
//                System.exit(1);
//            }
//
//            InputFileType infile = new InputFileType();
//            infile.setName(fileName);
//            infile.setLocation(new URI(address));
//            inputFiles.add(infile);
//        }
//    }

    // get list of attachments from command-line
    String[] attachFiles = line.getOptionValues("b");
    if (attachFiles != null) {
        for (int i = 0; i < attachFiles.length; i++) {
            DataHandler dh = new DataHandler(new FileDataSource(attachFiles[i]));
            InputFileType infile = new InputFileType();
            File f = new File(attachFiles[i]);
            infile.setName(f.getName());
            infile.setAttachment(dh);
            inputFiles.add(infile);
        }	
    }

    // add the files to the parameters
    if (!inputFiles.isEmpty()) {
      in.setInputFile(inputFiles.toArray(new InputFileArray[0]));
    }

    // set up a non-blocking call
    System.out.println("Making non-blocking invocation on Opal service -");
    JobSubOutputType subOut = appServicePort.launchJob(in);
    System.out.println("Received jobID: " + subOut.getJobID());
    
    StatusOutputType status = subOut.getStatus();
    System.out.println("Current Status:\n" +
                       "\tCode: " + status.getCode() + "\n" +
                       "\tMessage: " + status.getMessage() + "\n" +
                       "\tOutput Base URL: " + status.getBaseURL());
    */
  }

  public class JobFeedback implements FeedbackHandler {
    private HTMLTemplate tmplMessage;
    private List<HTMLSub> feedback;

    public JobFeedback() {
      this.tmplMessage = SubmitJobServlet.this.tmplWhine.getSubtemplate("message");
      this.feedback = new ArrayList<HTMLSub>();
    }

    public void whine(String message) {
      feedback.add(this.tmplMessage.toSub().set("text", message));
    }

    public boolean hasErrors() {
      return !feedback.isEmpty(); 
    }

    public void displayErrors(HttpServletResponse response) throws IOException {
      SubmitJobServlet.this.tmplWhine.toSub().set("message", feedback).output(
          response.getWriter());
    }
  }
}

