package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.MotifDataSource;
import au.edu.uq.imb.memesuite.db.GomoDB;
import au.edu.uq.imb.memesuite.db.GomoDBList;
import au.edu.uq.imb.memesuite.db.GomoDBSecondary;
import au.edu.uq.imb.memesuite.db.MotifDBList;
import au.edu.uq.imb.memesuite.servlet.util.*;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;
import au.edu.uq.imb.memesuite.util.FileCoord;

import java.io.*;
import java.util.*;
import java.util.logging.Level;
import java.util.logging.Logger;

import javax.activation.DataSource;
import javax.servlet.*;
import javax.servlet.http.*;

import static au.edu.uq.imb.memesuite.servlet.util.WebUtils.*;


public class Gomo extends SubmitJob<Gomo.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplVerify;
  private ComponentHeader header;
  private ComponentMotifs motifs;
  private ComponentGomo gomoSequences;
  private ComponentJobDetails jobDetails;
  private ComponentAdvancedOptions advBtn;
  private ComponentSubmitReset submitReset;
  private ComponentFooter footer;

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.web.gomo");
  
  protected static class Data {
    public String email;
    public String description;
    public MotifDataSource motifs;
    public GomoDB gomoSequences;
    public Double threshold;
    public Integer shuffleRounds;
    public boolean multiGenome;
  }

  public Gomo() {
    super("GOMO");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    ServletContext context = this.getServletContext();
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute("au.edu.uq.imb.memesuite.cache");
    MotifDBList motifDb = (MotifDBList)context.getAttribute("au.edu.uq.imb.memesuite.motifdb");
    GomoDBList gomoDb = (GomoDBList)context.getAttribute("au.edu.uq.imb.memesuite.gomodb");
    // load the templates
    tmplMain = cache.loadAndCache("/WEB-INF/templates/gomo.tmpl");
    tmplVerify = cache.loadAndCache("/WEB-INF/templates/gomo_verify.tmpl");
    header = new ComponentHeader(cache, version, tmplMain.getSubtemplate("header"));
    motifs = new ComponentMotifs(cache, tmplMain.getSubtemplate("motifs"), motifDb);
    gomoSequences = new ComponentGomo(cache, tmplMain.getSubtemplate("gomo_sequences"), gomoDb);
    jobDetails = new ComponentJobDetails(cache);
    advBtn = new ComponentAdvancedOptions(cache);
    submitReset = new ComponentSubmitReset(cache);
    footer = new ComponentFooter(cache, version, contact, devContact);
  }

  @Override
  protected void displayForm(HttpServletRequest request, HttpServletResponse response) throws IOException {
    HTMLSub main = tmplMain.toSub();
    main.set("help", new HTMLSub[]{header.getHelp(), motifs.getHelp(),
        gomoSequences.getHelp(), jobDetails.getHelp(), advBtn.getHelp(),
        submitReset.getHelp(), footer.getHelp()});
    main.set("header", header.getComponent());
    main.set("motifs", motifs.getComponent());
    main.set("gomo_sequences", gomoSequences.getComponent());
    main.set("job_details", jobDetails.getComponent());
    main.set("advanced_options", advBtn.getComponent());
    main.set("submit_reset", submitReset.getComponent());
    main.set("footer", footer.getComponent());
    response.setContentType("text/html");
    main.output(response.getWriter());
  }

  @Override
  protected Data checkParameters(FeedbackHandler feedback,
      HttpServletRequest request) throws IOException, ServletException {
    // setup default file names
    FileCoord namer = new FileCoord();
    FileCoord.Name motifsName = namer.createName("motifs.meme");
    namer.createName("description");
    namer.createName("address_file");
    Data data = new Data();
    // get the job details
    data.email = jobDetails.getEmail(request, feedback);
    data.description = jobDetails.getDescription(request);
    // get the motifs
    data.motifs =  (MotifDataSource)motifs.getMotifs(motifsName, request, feedback);
    // get the sequences
    data.gomoSequences = gomoSequences.getGomoSequences(request);
    data.threshold = paramNumber(feedback, "q-value threshold", request, "threshold", 0.0, 0.5, 0.05);
    data.shuffleRounds = paramInteger(feedback, "shuffle rounds", request, "shuffle_rounds", 1, null, 10);
    data.multiGenome = paramBool(request, "multi_genome");
    return data;
  }

  @Override
  protected String getUserEmail(Data data) {
    return data.email;
  }

  @Override
  protected String getUserDescription(Data data) {
    return data.description;
  }

  @Override
  protected HTMLSub generateMessage(Data data) {
    return this.tmplVerify.toSub(); //TODO stub
  }

  @Override
  protected String generateCommand(Data data) {
//    gomo_webservice [options] <motif> <GO map> (<sequences> <background>)+
//
//      Options:
//        -shuffle_scores <times> shuffle scores
//        -t <threshold>          q-value threshold
//        -help                   brief help message
//
//      Files present in the server gomo databases can be specified by appending 'db/'
//      to the file name.
    StringBuilder args = new StringBuilder();
    if (data.shuffleRounds != null) addArgs(args, "-shuffle_scores", data.shuffleRounds);
    if (data.threshold != null) addArgs(args, "-t", data.threshold);
    addArgs(args, data.motifs.getName());
    addArgs(args, "db/" + data.gomoSequences.getGoMapFileName());
    addArgs(args, "db/" + data.gomoSequences.getSequenceFileName());
    addArgs(args, "db/" + data.gomoSequences.getBackgroundFileName());
    if (data.multiGenome) {
      for (GomoDBSecondary secondary : data.gomoSequences.getSecondaries()) {
        addArgs(args, "db/" + secondary.getSequenceFileName());
        addArgs(args, "db/" + secondary.getBackgroundFileName());
      }
    }
    return args.toString();
  }

  @Override
  protected List<DataSource> getFileSources(Data data) {
    ArrayList<DataSource> list = new ArrayList<DataSource>();
    if (data.motifs != null) list.add(data.motifs);
    return list;
  }

  @Override
  protected void cleanUp(Data data) {
    if (data.motifs != null) {
      if (!data.motifs.getFile().delete()) {
        logger.log(Level.WARNING, "Unable to delete temporary file " +
            data.motifs.getFile());
      }
    }
  }
}

