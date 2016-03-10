#!/bin/bash
source /etc/cfncluster/cfnconfig

export AWS_DEFAULT_REGION=${cfn_region}
instance_id=$(curl http://169.254.169.254/latest/meta-data/instance-id)
if [ "$cfn_node_type" == "MasterServer" ]
then
  mkdir /home/meme
  mkdir /home/meme-data
  touch /home/meme/test.txt
  touch /home/meme-date/test.txt
  aws  ec2 attach-volume --volume-id vol-dfd61266 --device /dev/xvdf  --instance-id ${instance_id}
  aws  ec2 attach-volume --volume-id vol-ced51177 --device /dev/xvdg  --instance-id ${instance_id}
  #aws ec2 associate-address --instance-id ${instance_id} --public-ip 52.24.237.250
  sleep 60
  adduser meme

  mount /dev/xvdf  /home/meme
  mount /dev/xvdg  /home/meme-data
  chown -R meme:meme /home/meme
  chown -R meme:meme /home/meme-data
  /sbin/service nfs restart
  yum -y install mysql
  yum -y install mysql-server
  /etc/init.d/mysqld start
fi
yum -y install ant
yum -y install perl-XML-Simple
curl -L http://cpanmin.us | perl - --sudo App::cpanminus
cpanm HTML::Template
cpanm Log::Log4perl
cpanm Math::CDF
cpanm XML::Compile
cpanm XML::Compile::SOAP11
cpanm XML::Compile::WSDL11

#create database opal2_db;
#create user 'opal_user'@'localhost' identified by '';
#grant all on opal2_db.* to 'opal_user'@'localhost';
#(change SGE_ROOT and JAVA_HOME in .bashrc)
#(redirect port 80 to 8080)
#ProxyPass / http://localhost:8080/
#ProxyPassReverse / http://localhost:8080/
