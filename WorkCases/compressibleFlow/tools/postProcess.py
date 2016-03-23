# post_processing via restart 
from os import listdir
from os.path import isfile, join, splitext
import subprocess
import sys
import time

# set up list of res files
templateInput = "channelDev.inp"
executable = "wlt_3d_parallel_channel_isothermal.out"
nProcs = 4
resDir = "./channel_test/"
filenameList = [f for f in listdir(resDir) if isfile(join(resDir, f) ) and f.endswith(".com.res") ]


#for filename in filenameList:
for filename in filenameList:
  # Get station_num
  if filename.endswith('.com.res'):
    station_num_str = filename[-12:-8]

  #print filename
  #f = open('workingFile.inp', 'w')
  inpFile = filename+".inp"
  f = open(inpFile, 'w')
  tmpDir = ""
  tmpFile = ""
  # stream through template input file
  with open(templateInput, "r") as filestream:
    for line in filestream:
      # Search for restart file name
      if line.find("IC_filename") != -1: 
        newline = "IC_filename = \'" + resDir + filename + "\'\n" 
        f.write(newline) 
        #print newline
      elif line.find("IC_restart_station") !=-1:
        newline = "IC_restart_station = " + station_num_str + "\n" 
        f.write(newline) 
      else:
        f.write(line) 

      if line.find("file_gen") != -1:
        #tmpFile = line[(line.find("=")+1):] 
        tmpFile = line.split('\'')[1::2]
        tmpFile = tmpFile[0]
        tmpFile = tmpFile.rstrip()
        #tmpFile = tmpFile.lstrip()
      if line.find("results_dir") == 0:
        tmpDir = line.split('\'')[1::2]
        tmpDir = tmpDir[0]
        tmpDir = tmpDir.rstrip()
        #tmpDir = tmpDir.lstrip()
  f.close()
  # generate execution string
  #time.sleep(5)
  executionStr = "mpirun -np " + str(nProcs) + " " + "./" +  executable + " " + inpFile 
  log_file = open(filename+ ".log", 'a+')
  print executionStr
  callReturn = subprocess.call(executionStr.split(), stdout=log_file, stderr=log_file )
  print "callReturn", callReturn
  log_file.close()
  # TODO: execute string
  #print executionStr

  # TODO: wait for completion

  # TODO: Delete res files that were written as a result of this execution
  log_file = open("_rm.log", 'a+')
  deleteList = [f for f in listdir(tmpDir) if isfile(join(resDir, f) ) and f.endswith(".res") and f.find(tmpFile) != -1]
  for delFile in deleteList:
    executionStr = "rm -f " + tmpDir+delFile
    print executionStr
    callReturn = subprocess.call(executionStr.split(), stdout=log_file, stderr=log_file )
  log_file.close()



