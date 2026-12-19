package edu.sdsc.nbcr.opal2;

/**
 * Thrown when a job cannot be launched, monitored, or destroyed via DRMAA.
 */
public class JobLaunchException extends Exception {

    public JobLaunchException(String message) {
        super(message);
    }

    public JobLaunchException(String message, Throwable cause) {
        super(message, cause);
    }
}
