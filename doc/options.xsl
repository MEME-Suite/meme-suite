<?xml version="1.0"?>
<xsl:stylesheet version="1.0" xmlns:xsl="http://www.w3.org/1999/XSL/Transform">
<xsl:template match="@*|node()">
  <xsl:copy>
    <xsl:apply-templates select="@*|node()"/>
  </xsl:copy>
</xsl:template>
<xsl:template match="command-option[@name='bg-file']">
Read background frequencies from <i>&lt;bfile&gt;</i>. 
The default is to calculate the frequencies from the database.
If the argument is the keyword <code>motif-file</code>
the frequencies will be taken from the motif file.
</xsl:template>
<xsl:template match="command-option[@name='max-seqs']">
Print results for no more than <i>&lt;max&gt;</i>
sequences (default: all).
</xsl:template>
<xsl:template match="command-option[@name='motif']">
Use only the motif identified by <i>&lt;id&gt;</i>. 
This option may be repeated.
</xsl:template>
<xsl:template match="command-option[@name='progress']">
Print to standard error a progress
message after every <i>&lt;value&gt;</i> seconds.
</xsl:template>
<xsl:template match="command-option[@name='verbosity']">
Set the verbosity of status reports to standard error.
The default level is 2.
</xsl:template>
</xsl:stylesheet>
