package au.edu.uq.imb.memesuite.data;

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.util.Properties;
import java.util.concurrent.TimeUnit;
import java.util.prefs.BackingStoreException;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Stores the configuration values needed to run the MEME Suite.
 */
public class MemeSuiteProperties {
  private String version;
  private String websiteUrl;
  private String siteContact;
  private String developerContact;
  private File binDir;
  private File libexecDir;
  private File etcDir;
  private File dbDir;
  private File jobsDir;
  private String jobBackend;
  private String sendmail;
  private int jobExpiry;
  private long quotaDuration;
  private int quotaCount;
  private String drmaaQueue;
  private String drmaaQueueShort;
  
  public MemeSuiteProperties() throws BackingStoreException {
    // load the properties file
    Properties config = new Properties();
    InputStream inStream = Thread.currentThread().getContextClassLoader().
        getResourceAsStream("MemeSuite.properties");
    if (inStream == null) {
      throw new BackingStoreException("The properties file " +
        "\"MemeSuite.properties\" is required but it " +
        "could not be found in the classpath.");
    }
    try {
      config.load(inStream);
    } catch (IOException e) {
      throw new BackingStoreException(e);
    } catch (IllegalArgumentException e) {
      throw new BackingStoreException(e);
    }

    // get the version property
    if ((version = config.getProperty("version")) == null) {
      throw new BackingStoreException("The MEME Suite version string is " +
        "required. It should be listed in the file \"MemeSuite.properties\" " +
        "for the entry \"version\".");
    }
    // get the site URL property
    if ((websiteUrl = config.getProperty("site.url")) == null) {
      throw new BackingStoreException("The MEME Suite website URL is " +
        "required. It should be listed in the file \"MemeSuite.properties\" " +
        "for the entry \"site.url\".");
    }

    // get the contact property
    this.siteContact = config.getProperty("site.contact");
    // get the developer contact property
    if ((developerContact = config.getProperty("developer.contact")) == null) {
      throw new BackingStoreException("The MEME Suite developer contact is " +
          "required. It should be listed in the file " +
          "\"MemeSuite.properties\" for the entry \"developer.contact\".");
    }
    String expiry = config.getProperty("expiry");
    if (expiry == null) {
      throw new BackingStoreException("The MEME Suite job expiry time is " +
          "required. It should be listed in the file " +
          "\"MemeSuite.properties\" for the entry \"expiry\".");
    }
    jobExpiry = Integer.parseInt(expiry, 10);

    // get the bin property
    String bin = config.getProperty("bin.dir");
    if (bin == null) {
      throw new BackingStoreException("The MEME Suite bin folder is " +
          "required. It should be listed in the file " +
          "\"MemeSuite.properties\" for the entry \"bin.dir\".");
    }
    this.binDir = new File(bin);
    // get the libexec property
    String libexec = config.getProperty("libexec.dir");
    if (libexec == null) {
      throw new BackingStoreException("The MEME Suite libexec folder is " +
          "required. It should be listed in the file " +
          "\"MemeSuite.properties\" for the entry \"libexec.dir\".");
    }
    this.libexecDir = new File(libexec);
    // get the etc.dir property
    String etc = config.getProperty("etc.dir");
    if (etc == null) {
      throw new BackingStoreException("The MEME Suite etc folder is " +
          "required. It should be listed in the file " +
          "\"MemeSuite.properties\" for the entry \"etc.dir\".");
    }
    this.etcDir = new File(etc);
    // get the db.dir property
    String db = config.getProperty("db.dir");
    if (db == null) {
      throw new BackingStoreException("The MEME Suite etc folder is " +
          "required. It should be listed in the file " +
          "\"MemeSuite.properties\" for the entry \"etc.dir\".");
    }
    this.dbDir = new File(db);
    // get the jobs.dir property - the base directory job working directories
    // are created under, and served from, by the JobOutput servlet
    String jobs = config.getProperty("jobs.dir");
    if (jobs == null) {
      throw new BackingStoreException("The MEME Suite jobs folder is " +
          "required. It should be listed in the file " +
          "\"MemeSuite.properties\" for the entry \"jobs.dir\".");
    }
    this.jobsDir = new File(jobs);
    // get the job.backend property - "drmaa" to submit to a Grid Engine cluster,
    // or "fork" to run jobs as local subprocesses (for systems with no
    // DRMAA/cluster available)
    this.jobBackend = config.getProperty("job.backend", "drmaa");
    if (!jobBackend.equals("drmaa") && !jobBackend.equals("fork")) {
      throw new BackingStoreException("The MEME Suite job.backend property " +
          "must be either \"drmaa\" or \"fork\", but was \"" + jobBackend + "\".");
    }
    this.sendmail = config.getProperty("sendmail");
    String quota = config.getProperty("quota");
    quotaCount = 0;
    quotaDuration = 0;
    if (quota != null && !quota.matches("^\\s*$")) {
      Pattern QUOTA_RE = Pattern.compile("^\\s*(\\d+)\\s*/\\s*(\\d+)\\s*$");
      try {
        Matcher matcher = QUOTA_RE.matcher(quota);
        if (!matcher.matches()) throw new NumberFormatException();
        quotaCount = Integer.parseInt(matcher.group(1), 10);
        quotaDuration = Integer.parseInt(matcher.group(2), 10);
      } catch (NumberFormatException e) {
        throw new BackingStoreException("The quota must either " +
            "be unlisted/empty (indicating no limit) or be 2 positive integers " +
            "separated by a forward slash in the pattern COUNT/TIME. If " +
            "listed it should be in the file \"MemeSuite.properties\" for the " +
            "entry \"quota\".");
      }
    }
    // Get the Queue properties
    this.drmaaQueue = config.getProperty("drmaa_queue");
    this.drmaaQueueShort = config.getProperty("drmaa_queue_short");
  }

  public String getVersion() {
    return version;
  }

  public String getSiteURL() {
    return websiteUrl + (!websiteUrl.endsWith("/") ? "/" : "");
  }

  public String getSiteContact() {
    return siteContact;
  }

  public String getDeveloperContact() {
    return developerContact;
  }

  public File getBinDir() {
    return binDir;
  }

  public File getLibExecDir() {
    return libexecDir;
  }

  public File getDbDir() {
    return dbDir;
  }

  public File getEtcDir() {
    return etcDir;
  }

  public File getJobsDir() {
    return jobsDir;
  }

  public String getJobBackend() {
    return jobBackend;
  }

  public String getSendmail() {
    return sendmail;
  }

  public long getExpiryDelay() {
    return TimeUnit.DAYS.toMillis(jobExpiry);
  }

  public int getQuotaCount() {
    return quotaCount;
  }

  public long getQuotaDuration() {
    return quotaDuration;
  }

  public String getDrmaaQueue() {
    return drmaaQueue;
  }

  public String getDrmaaQueueShort() {
    return drmaaQueueShort;
  }
}
