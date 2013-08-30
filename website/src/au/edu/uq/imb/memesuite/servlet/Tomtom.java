package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.MotifDataSource;
import au.edu.uq.imb.memesuite.data.MotifInfo;
import au.edu.uq.imb.memesuite.db.MotifDB;
import au.edu.uq.imb.memesuite.db.MotifDBFile;
import au.edu.uq.imb.memesuite.db.MotifDBList;
import au.edu.uq.imb.memesuite.servlet.util.*;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;
import au.edu.uq.imb.memesuite.util.FileCoord;

import java.io.*;
import java.util.*;

import javax.activation.DataSource;
import javax.servlet.*;
import javax.servlet.http.*;

import static au.edu.uq.imb.memesuite.servlet.util.WebUtils.*;


public class Tomtom extends SubmitJob<Tomtom.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplVerify;
  private ComponentHeader header;
  private ComponentMotifs query;
  private ComponentMotifs target;
  private ComponentJobDetails jobDetails;
  private ComponentAdvancedOptions advBtn;
  private ComponentSubmitReset submitReset;
  private ComponentFooter footer;
  
  protected static class Data {
    public String email;
    public String description;
    public MotifDataSource queryMotifs;
    public MotifInfo targetMotifs;
    public String comparisonFunction;
    public boolean isEvalueThreshold;
    public double threshold;
    public boolean completeScoring;
    public boolean sendToOpal;
    private List<Integer> motifIndexes;
    private List<String> motifIds;
  }

  public Tomtom() {
    super("TOMTOM");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    ServletContext context = this.getServletContext();
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute("au.edu.uq.imb.memesuite.cache");
    MotifDBList motifDb = (MotifDBList)context.getAttribute("au.edu.uq.imb.memesuite.motifdb");
    // load the template
    this.tmplMain = cache.loadAndCache("/WEB-INF/templates/tomtom.tmpl");
    this.tmplVerify = cache.loadAndCache("/WEB-INF/templates/tomtom_verify.tmpl");
    footer = new ComponentFooter(cache, version, contact, devContact);
    header = new ComponentHeader(cache, version, tmplMain.getSubtemplate("header"));
    query = new ComponentMotifs(cache, tmplMain.getSubtemplate("query_motifs"), motifDb);
    target = new ComponentMotifs(cache, tmplMain.getSubtemplate("target_motifs"), motifDb);
    jobDetails = new ComponentJobDetails(cache);
    advBtn = new ComponentAdvancedOptions(cache);
    submitReset = new ComponentSubmitReset(cache);
    footer = new ComponentFooter(cache, version, contact, devContact);
  }

  @Override
  protected void displayForm(HttpServletRequest request, HttpServletResponse response) throws IOException {
    HTMLSub main = tmplMain.toSub();
    main.set("help", new HTMLSub[]{header.getHelp(), query.getHelp(),
        jobDetails.getHelp(), advBtn.getHelp(),
        submitReset.getHelp(), footer.getHelp()});
    main.set("header", header.getComponent());
    main.set("query_motifs", query.getComponent());
    main.set("target_motifs", target.getComponent());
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
    FileCoord namer = new FileCoord();
    FileCoord.Name queryName = namer.createName("query_motifs");
    FileCoord.Name targetName = namer.createName("target_motifs");
    Data data = new Data();
    // get the job details
    data.email = jobDetails.getEmail(request, feedback);
    data.description = jobDetails.getDescription(request);
    // get the query motifs
    data.queryMotifs =  (MotifDataSource)query.getMotifs(queryName, request, feedback);
    // get the target motifs
    data.targetMotifs =  target.getMotifs(targetName, request, feedback);
    // get the comparison function
    data.comparisonFunction = paramChoice(request, "comparison_function", "pearson", "ed", "sandelin");
    // get the cut-off threshold
    data.isEvalueThreshold = paramBool(request, "thresh_type");
    data.threshold = paramNumber(feedback,
        (data.isEvalueThreshold ? "E-value threshold" : "q-value threshold"),
        request, "thresh", 0.0,
        (data.isEvalueThreshold ? null : 1.0 - Math.ulp(1.0)), //don't allow q-value of 1 because it's silly
        (data.isEvalueThreshold ? 10 : 0.1));
    // should overlaps be ignored or included in scoring?
    data.completeScoring = paramBool(request, "complete_scoring");
    // decide if the job should be sent to Opal
    data.sendToOpal = true; //TODO implement running instantly
    data.motifIds = Collections.emptyList();
    data.motifIndexes = Collections.emptyList();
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
//    tomtom_webservice [options] <query motifs> <motif databases>
//
//      Options:
//        -dist (pearson|ed|sandelin)   distance function to use; default pearson
//        -ev <evalue>                  evalue threshold; default 10; not usable with -qv
//        -qv <qvalue>                  qvalue threshold; not usable with -ev
//        -m <name>                     filter query motifs by name (id); repeatable
//        -mi <index>                   filter query motifs by file order; repeatable
//        -uptargets <file>             uploaded target motifs
//        -incomplete_scores            don't included unaligned parts of the motif in scoring
//        -niced                        run tomtom niced
//        -help                         brief help message
    StringBuilder args = new StringBuilder();
    addArgs(args, "-dist", data.comparisonFunction,
        (data.isEvalueThreshold ? "-ev" : "-qv"), data.threshold);
    for (String id : data.motifIds) {
      addArgs(args, "-m", id);
    }
    for (Integer index : data.motifIndexes) {
      addArgs(args, "-mi", index);
    }
    if (data.targetMotifs instanceof MotifDataSource) {
      addArgs(args, "-uptargets", ((MotifDataSource) data.targetMotifs).getName());
    }
    if (!data.completeScoring) addArgs(args, "-incomplete_scores");
    if (!data.sendToOpal) addArgs(args, "-niced");
    addArgs(args, data.queryMotifs.getName());
    if (data.targetMotifs instanceof MotifDB) {
      for (MotifDBFile dbFile : ((MotifDB) data.targetMotifs).getMotifFiles()) {
        addArgs(args, dbFile.getFileName());
      }
    }
    return args.toString();
  }

  @Override
  protected List<DataSource> getFileSources(Data data) {
    List<DataSource> sources = new ArrayList<DataSource>();
    if (data.queryMotifs != null) sources.add(data.queryMotifs);
    if (data.targetMotifs != null && data.targetMotifs instanceof MotifDataSource) {
      sources.add((MotifDataSource) data.targetMotifs);
    }
    return sources;
  }

  @Override
  protected void cleanUp(Data data) {
    if (data.queryMotifs != null) {
      data.queryMotifs.getFile().delete();
    }
    if (data.targetMotifs != null && data.targetMotifs instanceof MotifDataSource) {
      ((MotifDataSource) data.targetMotifs).getFile().delete();
    }
  }
}

