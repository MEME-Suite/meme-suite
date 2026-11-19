package edu.sdsc.nbcr.opal2;

import java.util.Arrays;
import java.util.logging.Level;
import java.util.logging.Logger;

import org.ggf.drmaa.DrmaaException;
import org.ggf.drmaa.JobInfo;
import org.ggf.drmaa.JobTemplate;
import org.ggf.drmaa.Session;
import org.ggf.drmaa.SessionFactory;
import org.ggf.drmaa.UnsupportedAttributeException;

/**
 * Submits and monitors jobs via DRMAA (Grid Engine). One shared {@link Session}
 * is used for the whole process, matching how a DRMAA session is meant to be used;
 * individual jobs are identified purely by their DRMAA job handle, so this class
 * holds no per-job state of its own.
 */
final class DRMAAJobManager {

    private static final Logger logger = Logger.getLogger(DRMAAJobManager.class.getName());

    private static final Session session;

    static {
        SessionFactory factory = SessionFactory.getFactory();
        session = factory.getSession();
        try {
            session.init(null);
        } catch (DrmaaException e) {
            throw new ExceptionInInitializerError("Can't initialize DRMAA session: " + e.getMessage());
        }
    }

    private DRMAAJobManager() {
    }

    /**
     * Launches a job and returns its DRMAA job handle.
     */
    static String launchJob(ToolConfig toolConfig, ServerConfig serverConfig,
                             String argList, Integer numProcs, String workingDir)
            throws JobLaunchException {

        String args = toolConfig.defaultArgs();
        if (args == null) {
            args = argList;
        } else if (argList != null) {
            args = args + " " + argList;
        }
        if (args != null) args = args.trim();

        String cmd;
        String[] argsArray;
        if (toolConfig.parallel()) {
            if (numProcs == null) {
                throw new JobLaunchException("Number of processes unspecified for parallel job");
            }
            Integer systemProcs = serverConfig.numProcs();
            if (systemProcs != null && numProcs > systemProcs) {
                throw new JobLaunchException(
                        "Processors required - " + numProcs + ", available - " + systemProcs);
            }
            String mpiRun = serverConfig.mpiRun();
            if (mpiRun == null) {
                throw new JobLaunchException("No mpiRun command configured for running parallel job");
            }

            cmd = "/bin/sh";
            String newArgs = mpiRun +
                    " -machinefile $TMPDIR/machines" +
                    " -np " + numProcs + " " +
                    toolConfig.binaryLocation();
            args = (args != null && !args.isEmpty()) ? newArgs + " " + args : newArgs;
            argsArray = new String[]{"-c", args};
        } else {
            cmd = toolConfig.binaryLocation();
            if (args == null) args = "";
            argsArray = args.isEmpty() ? new String[0] : args.split("\\s+");
        }

        String drmaaPE = null;
        if (toolConfig.parallel()) {
            drmaaPE = nonEmpty(toolConfig.drmaaPE());
            if (drmaaPE == null) drmaaPE = serverConfig.defaultDrmaaPE();
            if (drmaaPE == null) {
                throw new JobLaunchException("No DRMAA parallel environment configured for parallel job");
            }
        }

        String drmaaQueue = nonEmpty(toolConfig.drmaaQueue());
        if (drmaaQueue == null) drmaaQueue = serverConfig.defaultDrmaaQueue();

        try {
            JobTemplate jt = session.createJobTemplate();
            StringBuilder nativeSpec = new StringBuilder();
            if (serverConfig.nativeSpecExtra() != null) {
                nativeSpec.append(serverConfig.nativeSpecExtra()).append(" ");
            }
            if (drmaaQueue != null && !drmaaQueue.isEmpty()) {
                nativeSpec.append("-q ").append(drmaaQueue).append(" ");
            }
            if (toolConfig.parallel()) {
                nativeSpec.append("-pe ").append(drmaaPE).append(" ").append(numProcs);
            }
            jt.setNativeSpecification(nativeSpec.toString());
            jt.setRemoteCommand(cmd);
            jt.setArgs(Arrays.asList(argsArray));
            jt.setWorkingDirectory(workingDir);
            jt.setErrorPath(":" + workingDir + "/stderr.txt");
            jt.setOutputPath(":" + workingDir + "/stdout.txt");
            if (serverConfig.hardLimitSeconds() != 0) {
                try {
                    jt.setHardRunDurationLimit(serverConfig.hardLimitSeconds());
                } catch (UnsupportedAttributeException e) {
                    logger.log(Level.WARNING, "Can't set hard limit - " + e.getMessage());
                }
            }
            String handle = session.runJob(jt);
            logger.info("DRMAA job has been submitted with id " + handle);
            session.deleteJobTemplate(jt);
            return handle;
        } catch (DrmaaException e) {
            throw new JobLaunchException("Error while running executable via DRMAA - " + e.getMessage(), e);
        }
    }

    /**
     * Blocks until the job leaves the queued/held states.
     */
    static void waitForActivation(String handle) throws JobLaunchException {
        try {
            int status;
            while ((status = session.getJobProgramStatus(handle)) == Session.QUEUED_ACTIVE ||
                    status == Session.SYSTEM_ON_HOLD ||
                    status == Session.USER_ON_HOLD ||
                    status == Session.USER_SYSTEM_ON_HOLD) {
                try {
                    Thread.sleep(3000);
                } catch (InterruptedException ie) {
                    Thread.currentThread().interrupt();
                    return;
                }
            }
        } catch (DrmaaException e) {
            throw new JobLaunchException("Can't get status for DRMAA job: " + handle + " - " + e.getMessage(), e);
        }
    }

    /**
     * Blocks until the job finishes, returning {@link JobStatusCode#DONE} or
     * {@link JobStatusCode#FAILED} based on its exit status.
     */
    static JobStatusCode waitForCompletion(String handle) throws JobLaunchException {
        JobInfo jobInfo;
        try {
            jobInfo = session.wait(handle, Session.TIMEOUT_WAIT_FOREVER);
        } catch (DrmaaException e) {
            throw new JobLaunchException("Exception while waiting for process to finish - " + e.getMessage(), e);
        }

        int exitValue;
        try {
            exitValue = jobInfo.getExitStatus();
        } catch (DrmaaException e) {
            logger.log(Level.WARNING, "Can't get exit value from DRMAA - treating job as failed");
            exitValue = -1;
        }
        return exitValue == 0 ? JobStatusCode.DONE : JobStatusCode.FAILED;
    }

    static void destroyJob(String handle) throws JobLaunchException {
        try {
            session.control(handle, Session.TERMINATE);
        } catch (DrmaaException e) {
            throw new JobLaunchException("Exception while trying to destroy process - " + e.getMessage(), e);
        }
    }

    private static String nonEmpty(String value) {
        return (value == null || value.isEmpty()) ? null : value;
    }
}
