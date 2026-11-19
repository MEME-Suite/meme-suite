package edu.sdsc.nbcr.opal2;

/**
 * The per-tool configuration needed to launch a job, replacing the Axis-deployed
 * per-tool XML {@code appConfig} files. Callers construct one of these directly
 * in Java for each tool/service they expose.
 *
 * @param binaryLocation the absolute path to the executable to run
 * @param defaultArgs    arguments always prepended to the caller-supplied argument
 *                       list, or null if there are none
 * @param parallel       whether this tool should be launched as a parallel (MPI) job
 * @param drmaaPE        the DRMAA parallel environment to use for a parallel job,
 *                       or null to fall back to {@link ServerConfig#defaultDrmaaPE()}
 * @param drmaaQueue     the DRMAA queue to submit to, or null to fall back to
 *                       {@link ServerConfig#defaultDrmaaQueue()}
 */
public record ToolConfig(
        String binaryLocation,
        String defaultArgs,
        boolean parallel,
        String drmaaPE,
        String drmaaQueue) {
}
