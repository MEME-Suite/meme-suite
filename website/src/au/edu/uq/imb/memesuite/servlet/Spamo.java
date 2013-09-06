package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.data.MotifDataSource;
import au.edu.uq.imb.memesuite.data.MotifInfo;
import au.edu.uq.imb.memesuite.data.SequenceDataSource;
import au.edu.uq.imb.memesuite.db.MotifDB;
import au.edu.uq.imb.memesuite.db.MotifDBFile;
import au.edu.uq.imb.memesuite.db.MotifDBList;
import au.edu.uq.imb.memesuite.db.SequenceDBList;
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

public class Spamo extends SubmitJob<Spamo.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplVerify;
  private ComponentHeader header;
  private ComponentMotifs primary;
  private ComponentMotifs secondaries;
  private ComponentSequences sequences;
  private ComponentJobDetails jobDetails;
  private ComponentAdvancedOptions advBtn;
  private ComponentSubmitReset submitReset;
  private ComponentFooter footer;

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.web.spamo");
  
  protected static class Data {
    public String email;
    public String description;
    public SequenceDataSource sequences;
    public MotifDataSource primary;
    public MotifInfo secondaries;
    public boolean dumpseqs;
    public Integer margin;
  }

  public Spamo() {
    super("SPAMO");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    ServletContext context = this.getServletContext();
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute("au.edu.uq.imb.memesuite.cache");
    MotifDBList motifDb = (MotifDBList)context.getAttribute("au.edu.uq.imb.memesuite.motifdb");
    SequenceDBList sequenceDB = (SequenceDBList)context.getAttribute("au.edu.uq.imb.memesuite.sequencedb");
    // load the templates
    tmplMain = cache.loadAndCache("/WEB-INF/templates/spamo.tmpl");
    tmplVerify = cache.loadAndCache("/WEB-INF/templates/spamo_verify.tmpl");
    header = new ComponentHeader(cache, version, tmplMain.getSubtemplate("header"));
    sequences = new ComponentSequences(cache, tmplMain.getSubtemplate("sequences"), sequenceDB);
    primary = new ComponentMotifs(cache, tmplMain.getSubtemplate("primary"), motifDb);
    secondaries = new ComponentMotifs(cache, tmplMain.getSubtemplate("secondaries"), motifDb);
    jobDetails = new ComponentJobDetails(cache);
    advBtn = new ComponentAdvancedOptions(cache);
    submitReset = new ComponentSubmitReset(cache);
    footer = new ComponentFooter(cache, version, contact, devContact);
  }

  @Override
  protected void displayForm(HttpServletRequest request, HttpServletResponse response) throws IOException {
    HTMLSub main = tmplMain.toSub();
    main.set("help", new HTMLSub[]{header.getHelp(), primary.getHelp(),
        sequences.getHelp(), jobDetails.getHelp(), advBtn.getHelp(),
        submitReset.getHelp(), footer.getHelp()});
    main.set("header", header.getComponent());
    main.set("sequences", sequences.getComponent());
    main.set("primary", primary.getComponent());
    main.set("secondaries", secondaries.getComponent());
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
    FileCoord.Name sequencesName = namer.createName("sequences.fa");
    FileCoord.Name primaryName = namer.createName("primary.meme");
    FileCoord.Name secondariesName = namer.createName("secondaries.meme");
    namer.createName("description");
    namer.createName("address_file");
    SequenceSpec spec = new SequenceSpec(true, false, 1, null, 1, null, null,
        EnumSet.of(Alphabet.DNA, Alphabet.RNA));
    Data data = new Data();
    // get the job details
    data.email = jobDetails.getEmail(request, feedback);
    data.description = jobDetails.getDescription(request);
    // get the motifs
    data.primary =  (MotifDataSource)primary.getMotifs(primaryName, request, feedback);
    data.secondaries = secondaries.getMotifs(secondariesName, request, feedback);
    // get the sequences
    data.sequences = (SequenceDataSource)sequences.getSequences(spec, sequencesName, request, feedback);
    // get the options
    data.dumpseqs = paramBool(request, "dumpseqs");
    data.margin = null; //TODO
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
//    spamo_webservice [options] <sequences file> <primary motif> <secondary db patterns>
//
//      Options:
//        -uploaded <file>  file containing uploaded secondary motif database
//        -margin <margin>  margin parameter passed to spamo
//        -dumpseqs         dump the sequence matches to a file for each significant primary/secondary
//        -help             brief help message
    StringBuilder args = new StringBuilder();
    if (data.secondaries instanceof MotifDataSource) {
      addArgs(args, "-uploaded", ((MotifDataSource) data.secondaries).getName());
    }
    if (data.margin != null) addArgs(args, "-margin", data.margin);
    if (data.dumpseqs) addArgs(args, "-dumpseqs");
    addArgs(args, data.sequences.getName());
    addArgs(args, data.primary.getName());
    if (data.secondaries instanceof MotifDB) {
      for (MotifDBFile file : ((MotifDB) data.secondaries).getMotifFiles()) {
        addArgs(args, file.getFileName());
      }
    }
    return args.toString();
  }

  @Override
  protected List<DataSource> getFileSources(Data data) {
    ArrayList<DataSource> list = new ArrayList<DataSource>();
    if (data.sequences != null) list.add(data.sequences);
    if (data.primary != null) list.add(data.primary);
    if (data.secondaries != null && data.secondaries instanceof MotifDataSource) {
      list.add((MotifDataSource) data.secondaries);
    }
    return list;
  }

  @Override
  protected void cleanUp(Data data) {
    if (data.sequences != null) {
      if (!data.sequences.getFile().delete()) {
        logger.log(Level.WARNING, "Unable to delete temporary file " +
            data.sequences.getFile());
      }
    }
    if (data.primary != null) {
      if (!data.primary.getFile().delete()) {
        logger.log(Level.WARNING, "Unable to delete temporary file " +
            data.primary.getFile());
      }
    }
    if (data.secondaries != null && data.secondaries instanceof MotifDataSource) {
      if (!((MotifDataSource) data.secondaries).getFile().delete()) {
        logger.log(Level.WARNING, "Unable to delete temporary file " +
            ((MotifDataSource) data.secondaries).getFile());
      }
    }
  }
}

