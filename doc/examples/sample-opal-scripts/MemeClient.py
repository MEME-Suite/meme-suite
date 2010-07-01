"""
This script submits a MEME 
"""

from AppService_client import \
     AppServiceLocator, getAppMetadataRequest, launchJobRequest, \
     queryStatusRequest, getOutputsRequest, \
     launchJobBlockingRequest, getOutputAsBase64ByNameRequest
from AppService_types import ns0
from os import mkdir
from time import sleep
from ZSI.TC import String


# Retrieve a reference to the MEME 4.4 AppServicePort
baseURL = "http://ws.nbcr.net/"
appLocator = AppServiceLocator()
appServicePort = appLocator.getAppServicePort(baseURL + "opal2/services/MEME_4.4.0")
    
# Set up non-blocking job
req = launchJobRequest()
req._argList = "meme crp0.fasta -dna -mod zoops -nmotifs 3"
inputFiles = []
inputFile = ns0.InputFileType_Def('inputFile')
inputFile._name = 'crp0.fasta'
fastaFile = open("./crp0.fasta", "r")
fastaFileContents = fastaFile.read()
fastaFile.close()
inputFile._contents = fastaFileContents
inputFiles.append(inputFile)
req._inputFile = inputFiles

# Launch job and retrieve job ID
print "Launching remote MEME job"
resp = appServicePort.launchJob(req)
jobID = resp._jobID
print "Received Job ID:", jobID

# Poll for job status
status = resp._status
print "Polling job status"
while 1:
  # print current status
  print "Status:"
  print "\tCode:", status._code
  print "\tMessage:", status._message
  print "\tOutput Base URL:", status._baseURL

  if (status._code == 8) or (status._code == 4): # STATUS_DONE || STATUS_FAILED
    break

  print "Waiting 30 seconds"
  sleep(30)
  
  # Query job status
  status = appServicePort.queryStatus(queryStatusRequest(jobID))

# Retrieve job outputs, if execution is successful
if status._code == 8: # 8 = GramJob.STATUS_DONE

  # Create local directory to hold output files
  output_dir = 'meme_out'
  mkdir(output_dir);

  # Instantiate a collection of outputs
  outputs = appServicePort.getOutputs(getOutputsRequest(jobID))

  # Instantiate a request object for retrieving output files
  fileRequest = getOutputAsBase64ByNameRequest()

  # Retreive each output file and save to local directory.
  # MEME writes stdout and stderr to files that aren't listed
  # in the response, so we handle those separately.
  print "\tStandard Output:", outputs._stdOut
  localOutput = open(output_dir + '/' + "stdout.txt", "w")
  fileRequest._jobID = jobID
  fileRequest._fileName = "stdout.txt"
  content = appServicePort.getOutputAsBase64ByName(fileRequest)
  print >>localOutput, content
  localOutput.close()
  print "\tStandard Error:", outputs._stdErr
  localOutput = open(output_dir + '/' + "stderr.txt", "w")
  fileRequest._jobID = jobID
  fileRequest._fileName = "stderr.txt"
  content = appServicePort.getOutputAsBase64ByName(fileRequest)
  print >>localOutput, content
  localOutput.close()
  # Loop for all the output files.
  for outputFile in outputs._outputFile:
    # List of output files include 'bin' directory which we should skip.
    if outputFile._name == "bin":
      # Bin is a directory, and not of intereest
      # so skip it
      continue
    print "\t" + outputFile._name, ":", outputFile._url
    localOutput = open(output_dir + '/' + outputFile._name, "w")
    fileRequest._jobID = jobID
    fileRequest._fileName = outputFile._name
    content = appServicePort.getOutputAsBase64ByName(fileRequest)
    print >>localOutput, content
    localOutput.close()

# Set up blocking job
req = launchJobBlockingRequest()
req._argList = "meme crp0.fasta -dna -mod zoops -nmotifs 3"
inputFiles = []
inputFile = ns0.InputFileType_Def('inputFile')
inputFile._name = 'crp0.fasta'
sampleFile = open("./crp0.fasta", "r")
sampleFileString = sampleFile.read()
sampleFile.close()
inputFile._contents = sampleFileString
inputFiles.append(inputFile)
req._inputFile = inputFiles

# Launch a blocking job
print "Launching blocking MEME job"
resp = appServicePort.launchJobBlocking(req)
print "Status:", resp._status._code, "-", resp._status._message
print "Base Output URL:", resp._status._baseURL

# Retrieve job outputs, if execution is successful
if status._code == 8: # 8 = GramJob.STATUS_DONE
  # Create local directory to hold output files
  output_dir = 'blocking_meme_out'
  mkdir(output_dir);

  # Instantiate a request object for reteiving output files
  req = getOutputAsBase64ByNameRequest()

  # Retreive each output file and save to local directory.
  # MEME writes stdout and stderr to files that aren't listed
  # in the response, so we handle those separately.
  out = resp._jobOut
  print "\tStandard Output:", out._stdOut
  output = open(output_dir + '/' + "stdout.txt", "w")
  req._jobID = jobID
  req._fileName = "stdout.txt"
  content = appServicePort.getOutputAsBase64ByName(req)
  print >>output, content
  output.close()
  print "\tStandard Error:", out._stdErr
  output = open(output_dir + '/' + "stderr.txt", "w")
  req._jobID = jobID
  req._fileName = "stderr.txt"
  content = appServicePort.getOutputAsBase64ByName(req)
  print >>output, content
  output.close()
  # Loop for all the output files.
  resp = appServicePort.getOutputs(getOutputsRequest(jobID))
  for outputFile in resp._outputFile:
    # List of output files include 'bin' directory which we should skip.
    if outputFile._name == "bin":
      # Bin is a directory, and not of intereest
      # so skip it
      continue
    print "\t" + outputFile._name, ":", outputFile._url
    output = open(output_dir + '/' + outputFile._name, "w")
    req._jobID = jobID
    req._fileName = outputFile._name
    content = appServicePort.getOutputAsBase64ByName(req)
    print >>output, content
    output.close()
