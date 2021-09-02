FROM registry.access.redhat.com/ubi8

ENV meme_version 5.3.3

RUN dnf clean packages && \
    dnf install -y \
    gcc \
    ghostscript \
    hostname \
    java-devel \
    perl-CPAN \
    python2 \
    wget \
    expat-devel \
    perl-open \
    zlib-devel

# Needed for MPI support, but still working out MPI
# issues for Docker

#   libopenmpi-dev \
#   openmpi-bin \ 
#   openssh-server \

# Install required Perl modules
RUN cpan \
  Test::More \
  Env \
  Fatal \ 
  File::Which \
  HTML::Template \
  HTML::TreeBuilder \
  JSON \
  Log::Log4perl \
  Math::CDF \
  XML::SAX \
  XML::Simple
 
# Install Ant
ENV ANT_HOME /opt/ant
RUN mkdir ${ANT_HOME}  && \
    wget -O ant.tar.gz https://apache.osuosl.org/ant/binaries/apache-ant-1.9.15-bin.tar.gz && \
    tar xf ant.tar.gz -C ${ANT_HOME} --strip-components=1 && \
    rm ant.tar.gz
ENV PATH ${PATH}:${ANT_HOME}/bin

# Install Tomcat
ENV CATALINA_BASE /opt/tomcat9
ENV CATALINA_HOME /opt/tomcat9
RUN mkdir ${CATALINA_HOME} && \
    wget -O tomcat.tar.gz ftp://apache.cs.utah.edu/apache.org/tomcat/tomcat-9/v9.0.44/bin/apache-tomcat-9.0.44.tar.gz && \
    tar xf tomcat.tar.gz -C ${CATALINA_HOME} --strip-components=1  && \
    rm tomcat.tar.gz
 
# Install Opal

RUN wget -O opal.tar.gz https://downloads.sourceforge.net/project/opaltoolkit/opal2-core-java/2.5/opal-ws-2.5.tar.gz && \
    mkdir opal-src && \
    tar xf opal.tar.gz  -C opal-src --strip-components=1 && \
    rm opal.tar.gz && \
    cd  opal-src && \
    sed -ibak  "s@/path/to/catalina_home@${CATALINA_HOME}@" build.properties && \
 	  sed -ibak "s@path=deploy@path=${CATALINA_HOME}/opaldeploy@" etc/opal.properties && \
   ant install && \
   cd .. && \
   rm -r opal-src
 
# Install MEME Suite
RUN mkdir meme-src && \
    cd meme-src && \
    wget -O meme.tar.gz https://meme-suite.org/meme/meme-software/${meme_version}/meme-${meme_version}.tar.gz && \
    tar xf meme.tar.gz -C . --strip-components=1 && \
    rm meme.tar.gz && \
    ./configure --prefix=/opt/meme \
                --enable-build-libxml2 \
                --enable-build-libxslt \
								--enable-webservice=${CATALINA_HOME}/opaldeploy \
 								--enable-web=http://localhost:8080/opal2/services \
                --with-url=http://localhost:8080 && \
     make &&  \
     make install && \
     cd .. && \
     rm -r meme-src
ENV PATH "/opt/meme/bin:/opt/meme/libexec/meme-5.1.1/:$PATH"

#Install motif and GOMO databases
ENV MEME_DB=/opt/meme/share/meme-${meme_version}/db
RUN cd ${MEME_DB} && \
    wget -O motifs.tgz https://meme-suite.org/meme/meme-software/Databases/motifs/motif_databases.latest.tgz && \
    tar xf motifs.tgz && \
    rm motifs.tgz && \
    wget -O gomo.tgz https://meme-suite.org/meme/meme-software/Databases/gomo/gomo_databases.latest.tgz && \
    tar xf gomo.tgz && \
    rm gomo.tgz

# Drop the compiler
RUN dnf remove -y gcc

RUN mkdir /home/meme && \
    groupadd -r meme && useradd --no-log-init -r -g meme meme && \
	  chown -R meme:meme /opt/meme && \
	  chown -R meme:meme /home/meme && \
    chown -R meme:meme /opt/tomcat9

EXPOSE 8080	
EXPOSE 8000	
USER meme

WORKDIR /opt/tomcat9
CMD [ "/opt/tomcat9/bin/catalina.sh", "run" ]
WORKDIR /home/meme

#FROM tomcat:8.5
#COPY --from=builder /opt/meme /opt/meme

#RUN apt-get update && apt-get install -y \
#    libopenmpi-dev \
#    ghostscript \
#    libgs-dev \
#    libgd-dev \
#    libexpat1-dev \
#    zlib1g-dev \
#    libxml2-dev \
#    autoconf automake libtool \
#    libhtml-template-compiled-perl \
#    libxml-opml-simplegen-perl \
#    libxml-libxml-debugging-perl \
#    sudo \
#    openssh-server \
#	   dpkg-dev \
#	   gcc \
#	libapr1-dev \
#	libssl-dev \
#	make
#	
#	
#ENV ANT_HOME /opt/ant
#WORKDIR ${ANT_HOME}
#RUN curl -L -o dist.tar.gz --retry 3 http://apache-mirror.rbc.ru/pub/apache/ant/binaries/apache-ant-1.9.14-bin.tar.gz && \
#    tar -zxf dist.tar.gz --strip-components=1 && \
#    rm dist.tar.gz
#ENV PATH ${PATH}:${ANT_HOME}/bin
#
#
#WORKDIR /tmp/opaldist
#RUN curl -L -o dist.tar.gz https://downloads.sourceforge.net/project/opaltoolkit/opal2-core-java/2.5/opal-ws-2.5.tar.gz && \
#    tar -zxf dist.tar.gz --strip-components=1 && \
#    rm dist.tar.gz && \
#	sed -ibak  "s@/path/to/catalina_home@${CATALINA_HOME}@" build.properties && \
#	sed -ibak "s@path=deploy@path=${CATALINA_HOME}/opaldeploy@" etc/opal.properties && \
#	ant install
#
##There is damaged version of xalan in opal-2.5 distribution
#WORKDIR /tmp/xalandist	
#RUN curl -L -o dist.tar.gz --retry 3 http://mirror.linux-ia64.org/apache/xalan/xalan-j/binaries/xalan-j_2_7_2-bin.tar.gz && \
#    tar -zxf dist.tar.gz --strip-components=1 && \
#	rm dist.tar.gz && \
#    cp ./*.jar "${CATALINA_HOME}/lib" && \
#    rm -f ./*.jar "${CATALINA_HOME}/lib/xalan-2.7.0.jar"
#
#
#WORKDIR /tmp/memedist
#RUN curl -L -o dist.tar.gz --retry 3 https://meme-suite.org/meme/meme-software/${meme_version}/meme-${meme_version}.tar.gz && \
#    tar -zxf dist.tar.gz --strip-components=1 && \
#    rm dist.tar.gz
#
#RUN export PERL_MM_USE_DEFAULT=1 && \
#    for dep in $(perl scripts/dependencies.pl | sed -n 's/^\(.*\) missing.*$/\1/p') ; do echo  "install $dep" ; cpan "$dep" ; done
#	
#
## SUDDENLY Meme generates iframes with absolute urls to opal
## Which is hidden in the container :(
## So to do proper isolation we must put resolwable meme url in iframes.
## Lets apply a little patch to do so.
#COPY url-patch.diff .
#RUN patch -p0 < url-patch.diff
#
#RUN ./configure --prefix=/opt/meme --enable-build-libxml2 \
#                                   --enable-build-libxslt \
#								   --with-url=/ \
#								   --enable-webservice=${CATALINA_HOME}/opaldeploy \
#								   --enable-web=http://localhost:8080/opal2/services && \
#    make && \
#	make install 
#
#
#
#WORKDIR ${CATALINA_HOME}/webapps
#RUN unzip -d meme_${meme_version} meme_${meme_version}.war && \
#    rm meme_${meme_version}.war
#
#WORKDIR /home/meme
#
#COPY MemeSuite.properties .
#COPY entrypoint.sh .
#
#RUN groupadd -r meme && useradd --no-log-init -r -g meme meme && \
#    chown -R meme:meme /tmp/*dist && \
#	chown -R meme:meme /opt/meme && \
#	chown -R meme:meme /home/meme && \
#	chown -R meme:meme ${CATALINA_HOME}	
#
#EXPOSE 8080	
#USER meme
#
##RUN cd /tmp/memedist && \
##    make test	
#
#RUN rm -rf /tmp/*dist 
#
#RUN chmod +x entrypoint.sh	
#RUN chmod +w MemeSuite.properties	
#
#ENV PATH="/opt/meme/bin:/opt/meme/libexec/meme-5.1.0/:${PATH}"
#ENTRYPOINT [ "/home/meme/entrypoint.sh" ]
#CMD [ "startweb", "/" ]
