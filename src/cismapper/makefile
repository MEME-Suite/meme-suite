libexecdir = ../../BUILD/libexec/meme-5.0.4/

cismapper.exe: */*.cs */*.csproj *.pdb *.dll
	#xbuild
	msbuild
	mv CisMapper/bin/Debug/* .

install: cismapper.exe
	cp *.dll *.pdb *.exe $(libexecdir)
