package edu.sdsc.nbcr.opal2;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.concurrent.ConcurrentHashMap;

/**
 * Runs a job as a local subprocess instead of submitting it to a cluster.
 * For systems with no DRMAA/Grid Engine installation available.
 *
 * <p>Unlike {@link DRMAAJobManager}, a forked job's {@link Process} only exists
 * in this JVM's memory, so if the process is running {@link OpalJobService}
 * cannot reattach to it after a restart of the calling application - its final
 * status will be unrecoverable (reported as {@link JobStatusCode#UNKNOWN}) even
 * though the process may still be running or may have already finished.</p>
 */
final class ForkJobManager {

    private static final Map<String, Process> PROCESSES = new ConcurrentHashMap<>();

    private ForkJobManager() {
    }

    /**
     * Starts the job as a local subprocess and returns its PID (as a string) to
     * use as a handle for the other methods here.
     */
    static String launchJob(ToolConfig toolConfig, String argList, String workingDir)
            throws JobLaunchException {

        String args = toolConfig.defaultArgs();
        if (args == null) {
            args = argList;
        } else if (argList != null) {
            args = args + " " + argList;
        }

        List<String> command = new ArrayList<>();
        command.add(toolConfig.binaryLocation());
        if (args != null && !args.trim().isEmpty()) {
            command.addAll(Arrays.asList(args.trim().split("\\s+")));
        }

        try {
            ProcessBuilder pb = new ProcessBuilder(command);
            pb.directory(new File(workingDir));
            pb.redirectOutput(new File(workingDir, "stdout.txt"));
            pb.redirectError(new File(workingDir, "stderr.txt"));
            Process process = pb.start();
            String handle = Long.toString(process.pid());
            PROCESSES.put(handle, process);
            return handle;
        } catch (IOException e) {
            throw new JobLaunchException("Error while running executable via fork - " + e.getMessage(), e);
        }
    }

    /**
     * A forked process is active as soon as it starts, so there is nothing to
     * wait for here.
     */
    static void waitForActivation(String handle) {
    }

    static JobStatusCode waitForCompletion(String handle) throws JobLaunchException {
        Process process = PROCESSES.remove(handle);
        if (process == null) {
            // most likely this JVM restarted after the process was launched - its
            // real exit status can't be recovered
            return JobStatusCode.UNKNOWN;
        }
        try {
            int exitValue = process.waitFor();
            return exitValue == 0 ? JobStatusCode.DONE : JobStatusCode.FAILED;
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            throw new JobLaunchException("Interrupted while waiting for forked process to finish", e);
        }
    }

    static void destroyJob(String handle) {
        Process process = PROCESSES.get(handle);
        if (process != null) process.destroy();
    }
}
