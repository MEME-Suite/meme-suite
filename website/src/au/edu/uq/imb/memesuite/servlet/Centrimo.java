package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.*;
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


public class Centrimo extends SubmitJob<Centrimo.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplVerify;
  private ComponentHeader header;
  private ComponentMotifs motifs;
  private ComponentSequences sequences;
  private ComponentSequences comparative;
  private ComponentJobDetails jobDetails;
  private ComponentAdvancedOptions advBtn;
  private ComponentSubmitReset submitReset;
  private ComponentFooter footer;

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.web.centrimo");
  
  protected static class Data {
    public String email;
    public String description;
    public boolean local;
    public boolean compare;
    public SequenceDataSource sequences;
    public SequenceDataSource comparative;
    public MotifInfo motifs;
    public String strands;
    public double minScore;
    public boolean optScore;
    public Double maxRegion;
    public double evalueThreshold;
    public boolean storeIds;
    public NamedFileDataSource background;
  }

  public Centrimo() {
    super("CENTRIMO");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    ServletContext context = this.getServletContext();
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute("au.edu.uq.imb.memesuite.cache");
    MotifDBList motifDb = (MotifDBList)context.getAttribute("au.edu.uq.imb.memesuite.motifdb");
    SequenceDBList sequenceDB = (SequenceDBList)context.getAttribute("au.edu.uq.imb.memesuite.sequencedb");
    // load the templates
    tmplMain = cache.loadAndCache("/WEB-INF/templates/centrimo.tmpl");
    tmplVerify = cache.loadAndCache("/WEB-INF/templates/centrimo_verify.tmpl");
    header = new ComponentHeader(cache, version, tmplMain.getSubtemplate("header"));
    motifs = new ComponentMotifs(cache, tmplMain.getSubtemplate("motifs"), motifDb);
    sequences = new ComponentSequences(cache, tmplMain.getSubtemplate("sequences"), sequenceDB);
    comparative = new ComponentSequences(cache, tmplMain.getSubtemplate("comparative"), sequenceDB);
    jobDetails = new ComponentJobDetails(cache);
    advBtn = new ComponentAdvancedOptions(cache);
    submitReset = new ComponentSubmitReset(cache);
    footer = new ComponentFooter(cache, version, contact, devContact);
  }

  @Override
  protected void displayForm(HttpServletRequest request, HttpServletResponse response) throws IOException {
    HTMLSub main = tmplMain.toSub();
    main.set("help", new HTMLSub[]{header.getHelp(), motifs.getHelp(),
        sequences.getHelp(), jobDetails.getHelp(), advBtn.getHelp(),
        submitReset.getHelp(), footer.getHelp()});
    main.set("header", header.getComponent());
    main.set("sequences", sequences.getComponent());
    main.set("comparative", comparative.getComponent());
    main.set("motifs", motifs.getComponent());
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
    FileCoord.Name comparativeName = namer.createName("comparative_sequences.fa");
    FileCoord.Name motifsName = namer.createName("motifs.meme");
    FileCoord.Name backgroundName = namer.createName("background");
    namer.createName("description");
    namer.createName("address_file");
    SequenceSpec spec = new SequenceSpec(true, false, 1, null, 1, null, null,
        EnumSet.of(Alphabet.DNA, Alphabet.RNA));
    Data data = new Data();
    // get the job details
    data.email = jobDetails.getEmail(request, feedback);
    data.description = jobDetails.getDescription(request);
    // get important configuration
    data.local = paramBool(request, "local");
    data.compare = paramBool(request, "compare");
    // get the sequences
    data.sequences = (SequenceDataSource)sequences.getSequences(spec, sequencesName, request, feedback);
    if (data.compare) {
      data.comparative = (SequenceDataSource)comparative.getSequences(spec, comparativeName, request, feedback);
    } else {
      data.comparative = null;
    }
    // get the motifs
    data.motifs =  motifs.getMotifs(motifsName, request, feedback);
    // get advanced options
    data.strands = paramChoice(request, "strands", "both", "both_flip", "given");
    data.minScore = paramNumber(feedback, "minimum score", request, "min_score", null, null, 5.0);
    data.optScore = paramBool(request, "opt_score");
    if (paramBool(request, "use_max_region")) {
      data.maxRegion = paramNumber(feedback, "maximum region size", request, "max_region", null, null, 200.0);
    } else {
      data.maxRegion = null;
    }
    data.evalueThreshold = paramNumber(feedback, "evalue threshold", request, "evalue_threshold", 0.0, null, 10.0);
    data.storeIds = paramBool(request, "store_ids");
    data.background = paramFile(request, "background", backgroundName);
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
//    centrimo_webservice [options] <sequences file> <motif databases>
//
//      Options:
//        -local            compute the enrichment of all regions;
//                           default: central regions only
//        -score <score>    minimum score counted as hit
//        -optsc            search for optimized score above the threshold given by
//                           '-score' argument. Slow computation due to multiple tests
//        -ethresh <evalue> minimum E-value to report
//        -maxreg <region>  maximum region size to test
//        -neg <file>       plot a negative set of sequences against the default set
//                          and test each window with the Fisher Exact Test
//        -upmotifs <file>  uploaded motifs
//        -bfile <file>     background file (0-order)
//        -norc             don't scan with the reverse complement motif
//        -flip             allow 'fliping' of sequences causing rc matches to appear
//                           'reflected' around center
//        -noseq            don't store sequence ids in the output
//        -help             brief help message

    StringBuilder args = new StringBuilder();
    if (data.local) addArgs(args, "-local");
    addArgs(args, "-score", data.minScore);
    if (data.optScore) addArgs(args, "-optsc");
    addArgs(args, "-ethresh", data.evalueThreshold);
    if (data.maxRegion != null) addArgs(args, "-maxreg", data.maxRegion);
    if (data.compare) {
      addArgs(args, "-neg", data.comparative.getName());
    }
    if (data.motifs instanceof MotifDataSource) {
      addArgs(args, "-upmotifs", ((MotifDataSource) data.motifs).getName());
    }
    if (data.background != null) {
      addArgs(args, "-bfile", data.background.getName());
    }
    if (data.strands.equals("given")) addArgs(args, "-norc");
    else if (data.strands.equals("both_flip")) addArgs(args, "-flip");
    if (!data.storeIds) addArgs(args, "-noseq");
    addArgs(args, data.sequences.getName());
    if (data.motifs instanceof MotifDB) {
      for (MotifDBFile file : ((MotifDB) data.motifs).getMotifFiles()) {
        addArgs(args, file.getFileName());
      }
    }
    return args.toString();
  }

  @Override
  protected List<DataSource> getFileSources(Data data) {
    ArrayList<DataSource> list = new ArrayList<DataSource>();
    if (data.sequences != null) list.add(data.sequences);
    if (data.comparative != null) list.add(data.comparative);
    if (data.motifs != null && data.motifs instanceof MotifDataSource)  {
      list.add((MotifDataSource) data.motifs);
    }
    if (data.background != null) list.add(data.background);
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
    if (data.comparative != null) {
      if (!data.comparative.getFile().delete()) {
        logger.log(Level.WARNING, "Unable to delete temporary file " +
            data.comparative.getFile());
      }
    }
    if (data.motifs != null && data.motifs instanceof MotifDataSource) {
      if (!((MotifDataSource) data.motifs).getFile().delete()) {
        logger.log(Level.WARNING, "Unable to delete temporary file " +
            ((MotifDataSource) data.motifs).getFile());
      }
    }
    if (data.background != null) {
      if (!data.background.getFile().delete()) {
        logger.log(Level.WARNING, "Unable to delete temporary file " +
            data.background.getFile());
      }
    }
  }
}

