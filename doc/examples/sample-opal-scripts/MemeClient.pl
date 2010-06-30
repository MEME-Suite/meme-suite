#!/usr/bin/perl

use OpalServices;
use OpalTypes;
use File::Basename;

# Set the location of our service as well as the name of the pdb file to input
# A list of NBCR services can be found at http://ws.nbcr.net:8080/opal/servlet/AxisServlet
$location = "http://ws.nbcr.net/opal2/services/MEME_4.4.0";
$fastaFile = "./crp0.fasta";

# Instantiate a new service object to interact with.  Pass it the service location
$memeService = OpalServices->new(service_url => $location);

# Make a remote invocation using the service object to retrieve the application metadata
$result = $memeService->getAppMetadata();
print "App Metadata:\n";
print "\tUsage: ", $result->getUsage(),"\n";
print "\tInfo:\n";
print $result->getInfo(), "\n";

# Similar invocation for getting the application configuration
$result = $memeService->getAppConfig();
print "\nApp Config:\n";
print "\tBinary Location: ", $result->getBinaryLocation(),"\n";
print "\tDefault Args: ", $result->getDefaultArgs(),"\n";

# Set up job request
$req = JobInputType->new();

# Set commandline arguments for job.
$commandline = "meme crp0.fasta -dna -nmotifs 3";
$req->setArgs($commandline);

# Set up input file for job.
# Read FASTA into string
open MYFILE, $fastaFile;
my $file = do {local $/; <MYFILE>};
# Set name and content of input file.
$inputFile = InputFileType->new($fastaFile, $file);
# Attache input file to job.
$req->setInputFile($inputFile);

# Launch job and retrieve job ID
$result = $memeService->launchJob($req);
print "Job Launched:\n";
print "\tCode: ", $result->getCode(),"\n";
print "\tMessage: ", $result->getMessage(),"\n";
print "\tBase URL: ", $result->getBaseURL(),"\n";

# Loop until job is complete (GRAM status 8 = Finished)
$statuscode = 0;
$jobid = $result->getJobID();
while ($statuscode != 8) {
  $status = $memeService->queryStatus($jobid);
  $statuscode=$status->getCode();
  print "Query Status:\n";
  print "\tCode: ", $status->getCode(),"\n";
  print "\tMessage: ", $status->getMessage(),"\n";
  print "\tBase URL: ", $status->getBaseURL(),"\n";
  sleep(5);
}

# Get list of job output files
$output = $memeService->getOutputs($jobid);
@list = $output->getFiles();
print "\nList of output files:\n";
print "\tStandard Output: ",$output->getStdOut(),"\n";
print "\tStandard Error: ",$output->getStdErr(),"\n";
foreach (@list) {
  print "\t",$_->getName(), ": ",$_->getURL(),"\n";
  print "\nDownloading output file - : ";
# $req = OutputsByNameInputType->new($jobid,"sample.pqr");
# $result = $pdb2pqr->getOutputAsBase64ByName($req);
# $outfile = "sample.pqr";
# open OUTFILE, ">sample.pqr";
# print OUTFILE $result;
# close OUTFILE;
}

# Retrieve output file as a Base64 encoded binary
# print "\nDownloading output file - sample.pqr: ";
# $req = OutputsByNameInputType->new($jobid,"sample.pqr");
# $result = $pdb2pqr->getOutputAsBase64ByName($req);
# $outfile = "sample.pqr";
# open OUTFILE, ">sample.pqr";
# print OUTFILE $result;
# close OUTFILE;
# print "Done.\n";
