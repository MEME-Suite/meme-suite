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


public class Memechip extends SubmitJob<Memechip.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplVerify;
  private ComponentHeader header;
  private ComponentMotifs motifs;
  private ComponentSequences sequences;
  private ComponentJobDetails jobDetails;
  private ComponentAdvancedOptions universalOpts;
  private ComponentAdvancedOptions memeOpts;
  private ComponentAdvancedOptions dremeOpts;
  private ComponentAdvancedOptions centrimoOpts;
  private ComponentSubmitReset submitReset;
  private ComponentFooter footer;

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.web.memechip");
  
  protected static class Data {
    public String email;
    public String description;
    public SequenceDataSource sequences;
    public MotifInfo motifs;
    // universal options
    public boolean norc;
    public NamedFileDataSource background;
    // MEME options
    String memeOptMode;
    int memeOptNMotifs;
    int memeOptMinW;
    int memeOptMaxW;
    Integer memeOptMinSites;
    Integer memeOptMaxSites;
    boolean memeOptPal; // look for palindromes
    // DREME options
    double dremeOptE;
    Integer dremeOptM;
    // CentriMo options
    double centrimoOptScore;
    Integer centrimoOptMaxReg;
    double centrimoOptEThresh;
    boolean centrimoOptLocal;
    boolean centrimoOptStoreIds;
  }

  public Memechip() {
    super("MEMECHIP");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    ServletContext context = this.getServletContext();
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute("au.edu.uq.imb.memesuite.cache");
    MotifDBList motifDb = (MotifDBList)context.getAttribute("au.edu.uq.imb.memesuite.motifdb");
    SequenceDBList sequenceDB = (SequenceDBList)context.getAttribute("au.edu.uq.imb.memesuite.sequencedb");
    // load the templates
    tmplMain = cache.loadAndCache("/WEB-INF/templates/meme-chip.tmpl");
    tmplVerify = cache.loadAndCache("/WEB-INF/templates/meme-chip_verify.tmpl");
    header = new ComponentHeader(cache, version, tmplMain.getSubtemplate("header"));
    motifs = new ComponentMotifs(cache, tmplMain.getSubtemplate("motifs"), motifDb);
    sequences = new ComponentSequences(cache, tmplMain.getSubtemplate("sequences"), sequenceDB);
    jobDetails = new ComponentJobDetails(cache);
    universalOpts = new ComponentAdvancedOptions(cache, tmplMain.getSubtemplate("adv_opts"));
    memeOpts = new ComponentAdvancedOptions(cache, tmplMain.getSubtemplate("meme_opts"));
    dremeOpts = new ComponentAdvancedOptions(cache, tmplMain.getSubtemplate("dreme_opts"));
    centrimoOpts = new ComponentAdvancedOptions(cache, tmplMain.getSubtemplate("centrimo_opts"));
    submitReset = new ComponentSubmitReset(cache);
    footer = new ComponentFooter(cache, version, contact, devContact);
  }

  @Override
  protected void displayForm(HttpServletRequest request, HttpServletResponse response) throws IOException {
    HTMLSub main = tmplMain.toSub();
    main.set("help", new HTMLSub[]{header.getHelp(), motifs.getHelp(),
        sequences.getHelp(), jobDetails.getHelp(), universalOpts.getHelp(),
        submitReset.getHelp(), footer.getHelp()});
    main.set("header", header.getComponent());
    main.set("motifs", motifs.getComponent());
    main.set("sequences", sequences.getComponent());
    main.set("job_details", jobDetails.getComponent());
    main.set("adv_opts", universalOpts.getComponent());
    main.set("meme_opts", memeOpts.getComponent());
    main.set("dreme_opts", dremeOpts.getComponent());
    main.set("centrimo_opts", centrimoOpts.getComponent());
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
    FileCoord.Name motifsName = namer.createName("motifs.meme");
    FileCoord.Name backgroundName = namer.createName("background");
    namer.createName("description");
    namer.createName("address_file");
    SequenceSpec spec = new SequenceSpec(true, false, 1, null, 1, null, null,
        EnumSet.of(Alphabet.DNA));
    Data data = new Data();
    // get the job details
    data.email = jobDetails.getEmail(request, feedback);
    data.description = jobDetails.getDescription(request);
    // get the motifs
    data.motifs =  motifs.getMotifs(motifsName, request, feedback);
    // get the sequences
    data.sequences = (SequenceDataSource)sequences.getSequences(spec, sequencesName, request, feedback);
    // get the universal options
    data.norc = paramBool(request, "norc");
    data.background = paramFile(request, "bfile", backgroundName);
    // get the MEME options
    data.memeOptMode = paramChoice(request, "meme_dist", "zoops", "oops", "anr");
    data.memeOptNMotifs = paramInteger(feedback, "MEME number of motifs", request, "meme_nmotifs", 1, null, 3);
    data.memeOptMinW = paramInteger(feedback, "MEME minimum motif width", request, "meme_minw", 2, 300, 6);
    data.memeOptMaxW = paramInteger(feedback, "MEME maximum motif width", request, "meme_maxw", 2, 300, 30);
    if (data.memeOptMinW > data.memeOptMaxW) {
      feedback.whine("The MEME minimum motif width is larger than the MEME maximum motif width.");
    }
    if (paramBool(request, "meme_minsites_enable")) {
      data.memeOptMinSites = paramInteger(feedback, "MEME minimum motif sites", request, "meme_minsites", 2, 600, 2);
    } else {
      data.memeOptMinSites = null;
    }
    if (paramBool(request, "meme_maxsites_enable")) {
      data.memeOptMaxSites = paramInteger(feedback, "MEME maximum motif sites", request, "meme_maxsites", 2, 600, 600);
      if (data.memeOptMinSites != null && data.memeOptMinSites > data.memeOptMaxSites) {
        feedback.whine("The MEME minimum motif sites is larger than the MEME maximum motif sites.");
      }
    } else {
      data.memeOptMaxSites = null;
    }
    data.memeOptPal = paramBool(request, "meme_pal");
    // get the DREME options
    data.dremeOptE = paramNumber(feedback, "DREME E-value threshold", request, "dreme_ethresh", 0.0, null, 0.05);
    if (paramBool(request, "dreme_nmotifs_enable")) {
      data.dremeOptM = paramInteger(feedback, "DREME motif count", request, "dreme_nmotifs", 0, null, 10);
    } else {
      data.dremeOptM = null;
    }
    // get the CentriMo options
    data.centrimoOptScore = paramNumber(feedback, "CentriMo match score threshold", request, "centrimo_score", null, null, 5.0);
    if (paramBool(request, "centrimo_maxreg_enable")) {
      data.centrimoOptMaxReg = paramInteger(feedback, "CentriMo maximum region", request, "centrimo_maxreg", 0, null, 200);
    } else {
      data.centrimoOptMaxReg = null;
    }
    data.centrimoOptEThresh = paramNumber(feedback, "CentriMo E-value threshold", request, "centrimo_ethresh", 0.0, null, 10.0);
    data.centrimoOptLocal = paramBool(request, "centrimo_local");
    data.centrimoOptStoreIds = paramBool(request, "centrimo_store_ids");
    return data;
  }

  @Override
  protected String getUserEmail(Data data) {
    return data.email;
  }

  @Override
  protected String getUserDescription(Data data) {
    return data.description;  // generated code
  }

  @Override
  protected HTMLSub generateMessage(Data data) {
    return this.tmplVerify.toSub(); //TODO stub
  }

  @Override
  protected String generateCommand(Data data) {
//    meme-chip_webservice [options] <sequences file> <motif databases>
//
//      Options:
//        -upmotif <file>             uploaded motifs
//        -bfile <bg file>            specifiy a background file
//        -norc                       search the given strand only.
//        -help                       brief help message
//
//      MEME Specific Options:
//        -meme-mod [oops|zoops|anr]  sites used in a single sequence
//        -meme-minw <num>            minimum motif width
//        -meme-maxw <num>            maximum motif width
//        -meme-nmotifs <num>         maximum number of motifs to find
//        -meme-minsites <num>        minimum number of sites per motif
//        -meme-maxsites <num>        maximum number of sites per motif
//        -meme-pal                   look for palindromes only
//
//      DREME Specific Options:
//        -dreme-e <num>              maximum motif E-value
//        -dreme-m <num>              maximum number of motifs to find
//
//      CentriMo Specific Options:
//        -centrimo-local             compute enrichment of all regions (not only central)
//        -centrimo-score <num>       minimum match score
//        -centrimo-maxreg <num>      maximum central enrichment region
//        -centrimo-ethresh <num>     threshold for reporting enrichment
//        -centrimo-noseq             don't store sequence ids in output
    StringBuilder args = new StringBuilder();
    if (data.motifs instanceof MotifDataSource) {
      addArgs(args, "-upmotif", ((MotifDataSource) data.motifs).getName());
    }
    if (data.background != null) {
      addArgs(args, "-bfile", data.background.getName());
    }
    if (data.norc) addArgs(args, "-norc");
    // MEME specific arguments
    addArgs(args, "-meme-mod", data.memeOptMode);
    addArgs(args, "-meme-minw", data.memeOptMinW);
    addArgs(args, "-meme-maxw", data.memeOptMaxW);
    addArgs(args, "-meme-nmotifs", data.memeOptNMotifs);
    if (data.memeOptMinSites != null) addArgs(args, "-meme-minsites", data.memeOptMinSites);
    if (data.memeOptMaxSites != null) addArgs(args, "-meme-maxsites", data.memeOptMaxSites);
    if (data.memeOptPal) addArgs(args, "-meme-pal");
    // DREME specific options
    addArgs(args, "-dreme-e", data.dremeOptE);
    if (data.dremeOptM != null) addArgs(args, "-dreme-m", data.dremeOptM);
    // CentriMo specific options
    if (data.centrimoOptLocal) addArgs(args, "-centrimo-local");
    addArgs(args, "-centrimo-score", data.centrimoOptScore);
    if (data.centrimoOptMaxReg != null) addArgs(args, "-centrimo-maxreg", data.centrimoOptMaxReg);
    addArgs(args, "-centrimo-ethresh", data.centrimoOptEThresh);
    if (!data.centrimoOptStoreIds) addArgs(args, "-centrimo-noseq");
    // sequences
    addArgs(args, data.sequences.getName());
    // motif databases
    if (data.motifs instanceof MotifDB) {
      for (MotifDBFile dbFile : ((MotifDB) data.motifs).getMotifFiles()) {
        addArgs(args, dbFile.getFileName());
      }
    }
    return args.toString();
  }

  @Override
  protected List<DataSource> getFileSources(Data data) {
    ArrayList<DataSource> list = new ArrayList<DataSource>();
    list.add(data.sequences);
    if (data.motifs instanceof MotifDataSource) {
      list.add((MotifDataSource) data.motifs);
    }
    if (data.background != null) {
      list.add(data.background);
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

