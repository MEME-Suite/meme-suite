package edu.sdsc.nbcr.opal2;

/**
 * The lifecycle states of a submitted job. Mirrors the vocabulary the old
 * GRAM/Axis based Opal service exposed (GramJob.STATUS_*), since callers
 * (meme-suite) already classify jobs using exactly these states.
 */
public enum JobStatusCode {
    UNSUBMITTED,
    PENDING,
    STAGE_IN,
    ACTIVE,
    STAGE_OUT,
    SUSPENDED,
    DONE,
    FAILED,
    UNKNOWN
}
