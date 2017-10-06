function print_ame_doc(id, doc_type) {
  var html;
  switch (doc_type) {
    case 'results-header':
      html = `
	<p id=results_tsv>
          AME outputs a tab-separated values (TSV) file ('ame.tsv') that contains one line for each motif
	  found to be significantly enriched.
	  The lines are sorted in order of decreasing statistical significance.
          The first line contains the (tab-separated) names of the fields.
	  Your command line is given at the end of the file in a comment line starting with the
	  character '#'.
	</p>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'results-table':
      html = `
	<p>
	  The <a href="@SITE_URL@/doc/ame-output-format.html#results_tsv">AME Results TSV Format</a> 
	  differs depending on the choice of method for measuring motif enrichment, as shown in the following table. 
	</p>
	<table style="width:100%" border=1>
	  <tr>
	    <th>Method</th>
	    <th colspan=19>Output Columns</th>
	  </tr>
	  <tr>
	    <th></th> 
	    <th>1</th>
	    <th>2</th>
	    <th>3</th>
	    <th>4</th>
	    <th>5</th>
	    <th>6</th>
	    <th>7</th>
	    <th>8</th>
	    <th>9</th>
	    <th>10</th>
	    <th>11</th>
	    <th>12</th>
	    <th>13 </th>
	    <th>14 </th>
	    <th>15 </th>
	    <th>16 </th>
	    <th>17 </th>
	    <th>18 </th>
	    <th>19 </th>
	  </tr>
	  <tr>
	    <td>fisher</td>
	    <td>rank </td>
	    <td>motif_DB </td>
	    <td>motif_ID </td>
	    <td>motif_alt_ID </td>
	    <td>consensus </td>
	    <td>p-value </td>
	    <td>adj_p-value </td>
	    <td>E-value</td>
	    <td>tests </td>
	    <td>FASTA_LE </td>
	    <td>pos </td>
	    <td>neg </td>
	    <td>PWM_GE</td>
	    <td>TP </td>
	    <td>%TP </td>
	    <td>FP </td>
	    <td>%FP </td>
	    <td> </td>
	    <td> </td>
	  </tr>
	  <tr>
	    <td>ranksum</td>
	    <td>rank </td>
	    <td>motif_DB </td>
	    <td>motif_ID </td>
	    <td>motif_alt_ID </td>
	    <td>consensus </td>
	    <td>p-value </td>
	    <td>adj_p-value </td>
	    <td>E-value</td>
	    <td>tests </td>
	    <td>FASTA_LE </td>
	    <td>pos </td>
	    <td>neg</td>
	    <td>U </td>
	    <td>pleft </td>
	    <td>pright </td>
	    <td>pboth </td>
	    <td>adj_pleft </td>
	    <td>adj_pright </td>
	    <td>adj_both</td>
	  </tr>
	  <tr>
	    <td>3dmhg</td>
	    <td>rank </td>
	    <td>motif_DB </td>
	    <td>motif_ID </td>
	    <td>motif_alt_ID </td>
	    <td>consensus </td>
	    <td>p-value </td>
	    <td>adj_p-value </td>
	    <td>E-value</td>
	    <td>tests </td>
	    <td>FASTA_LE </td>
	    <td>pos </td>
	    <td>neg</td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	  </tr>
	  <tr>
	    <td>4dmhg</td>
	    <td>rank </td>
	    <td>motif_DB </td>
	    <td>motif_ID </td>
	    <td>motif_alt_ID </td>
	    <td>consensus </td>
	    <td>p-value </td>
	    <td>adj_p-value </td>
	    <td>E-value</td>
	    <td>tests </td>
	    <td>FASTA_LE </td>
	    <td>pos </td>
	    <td>neg</td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	  </tr>
	  <tr>
	    <td>pearson</td>
	    <td>rank </td>
	    <td>motif_DB </td>
	    <td>motif_ID </td>
	    <td>motif_alt_ID </td>
	    <td>consensus </td>
	    <td>p-value </td>
	    <td>adj_p-value </td>
	    <td>E-value</td>
	    <td>tests </td>
	    <td>Pearson_CC </td>
	    <td>mean_squared_error </td>
	    <td>slope </td>
	    <td>intercept</td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	  </tr>
	  <tr>
	    <td>spearman</td>
	    <td>rank </td>
	    <td>motif_DB </td>
	    <td>motif_ID </td>
	    <td>motif_alt_ID </td>
	    <td>consensus </td>
	    <td>p-value </td>
	    <td>adj_p-value </td>
	    <td>E-value</td>
	    <td>tests </td>
	    <td>Spearman_CC</td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	    <td> </td>
	  </tr>
        </table>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'results-description':
      html = `
        <p>
          The names and meanings of each of the fields in <a href="http://meme-suite.org/doc/ame-output-format.html#results_tsv">AME Results TSV Format</a>,
          which depend on the method of enrichment analysis you chose, are described below.
        </p>
        <table class="dark" style="width:100%" border=1>
	  <tr> <th>method</th> <th>field</th> <th>name</th> <th>contents</th> </tr>	
    	  <tr> <td>all</td> <td>1</td> <td>rank</td> <td>the rank of the significance of the motif in the sorted results</td> </tr>
    	  <tr> <td>all</td> <td>2</td> <td>motif_DB</td> <td>the name of the file of motifs containing the motif</td> </tr>
    	  <tr> <td>all</td> <td>3</td> <td>motif_ID</td> <td>the ID of the motif</td> </tr>
    	  <tr> <td>all</td> <td>4</td> <td>motif_alt_ID</td> <td>the alternate ID of the motif</td> </tr>
    	  <tr> <td>all</td> <td>5</td> <td>consensus</td> <td>a consensus sequence computed for the motif (as described below)</td> </tr>
    	  <tr> <td>all</td> <td>6</td> <td>p-value</td> <td>the significance of the motif enrichment according to the test</td> </tr>
    	  <tr> <td>all</td> <td>7</td> <td>adj_p-value</td> <td>the significance, corrected for the number of tests performed</td> </tr>
    	  <tr> <td>all</td> <td>8</td> <td>E-value</td> <td>the adjusted <i>p</i>-value multiplied times the number of motifs in the input file(s)</td> </tr>
    	  <tr> <td>all</td> <td>9</td> <td>tests</td> <td>the number of tests performed; used in correcting the <i>p</i>-value</td> </tr>
	  <tr> <td colspan=4></td>
          <tr> <td>fisher, ranksum, 3dmhg, 4dmhg</td> <td>10</td> <td>FASTA_LE</td> <td>the optimal threshold for <b>labeling</b> sequences as positive;
            sequences with FASTA score less than or equal to the threshold are labeled as positive;
            this field will be contain the number of primary sequences if you provided
            a control file (using option <code>--control</code>); this field will contain the size of the
            partition if you specified one (using option <code>--fix-partition</code>)</td> </tr>
          <tr> <td>fisher, ranksum, 3dmhg, 4dmhg</td> <td>11</td> <td>pos</td> <td>number of sequences <b>labeled</b> as positive</td> </tr>
          <tr> <td>fisher, ranksum, 3dmhg, 4dmhg</td> <td>12</td> <td>neg</td> <td>number of sequences <b>labeled</b> as negative</td> </tr>
	  <tr> <td colspan=4></td>
          <tr> <td>fisher</td> <td>13</td> <td>PWM_GE</td> <td>the optimal threshold on PWM score for <b>classifying</b> sequences as positive;
                sequences with PWM score greater than or equal to the threshold are classified as positive</td> </tr>
          <tr> <td>fisher</td> <td>14</td> <td>TP</td> <td>the number of true positive sequences: sequences both <b>labeled</b> and <b>classified</b> as positive</td> </tr>
          <tr> <td>fisher</td> <td>15</td> <td>%TP</td> <td>the percentage of true positive sequences: percentage of sequences <b>labeled</b> positive and <b>classified</b> as positive</td> </tr>
          <tr> <td>fisher</td> <td>16</td> <td>FP</td> <td>the number of false positive sequences: sequences <b>labeled</b> negative but <b>classified</b> as positive</td> </tr>
          <tr> <td>fisher</td> <td>17</td> <td>%TP</td> <td>the percentage of false positive sequences: sequences <b>labeled</b> negative but <b>classified</b> as positive</td> </tr>
	  <tr> <td colspan=4></td>
          <tr> <td>ranksum</td> <td>13</td> <td>U</td> <td>the value of the Mann-Whitney <i>U</i> statistic</td> </tr>
          <tr> <td>ranksum</td> <td>14</td> <td>pleft</td> <td>the left-tailed <i>p</i>-value of the rank-sum test</td> </tr>
          <tr> <td>ranksum</td> <td>15</td> <td>pright</td> <td>the right-tailed <i>p</i>-value of the rank-sum test</td> </tr>
          <tr> <td>ranksum</td> <td>16</td> <td>pboth</td> <td>the two-tailed <i>p</i>-value of the rank-sum test</td> </tr>
          <tr> <td>ranksum</td> <td>17</td> <td>adj_pleft</td> <td>the left-tailed <i>p</i>-value of the rank-sum test, adjusted for multiple tests</td> </tr>
          <tr> <td>ranksum</td> <td>18</td> <td>adj_pright</td> <td>the right-tailed <i>p</i>-value of the rank-sum test, adjusted for multiple tests</td> </tr>
          <tr> <td>ranksum</td> <td>19</td> <td>adj_both</td> <td>the two-tailed <i>p</i>-value of the rank-sum test, adjusted for multiple tests</td> </tr>
	  <tr> <td colspan=4></td>
	  <tr> <td>pearson</td> <td>10</td> <td>Pearson_CC</td> <td>the correlation coefficient of the PWM and FASTA scores of positive sequences</td> </tr>
	  <tr> <td>pearson</td> <td>11</td> <td>mean_squared_error</td> <td>the mean-squared error of the regression line between PWM and FASTA scores</td> </tr>
	  <tr> <td>pearson</td> <td>12</td> <td>slope</td> <td>the slope of the regression line</td> </tr>
	  <tr> <td>pearson</td> <td>13</td> <td>intercept</td> <td>the y-intercept of the regression line</td> </tr>
	  <tr> <td colspan=4></td>
	  <tr> <td>spearman</td> <td>10</td> <td>Spearman_CC</td> <td>the correlation coefficient of the PWM and FASTA ranks of positive sequences</td> </tr>
        </table>
	  </ul>
	</p>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'sequences-header':
      html = `
        <p>AME outputs a tab-separated values (TSV) file ('sequences.tsv') containing one line for
	each sequence classified as 'positive' by AME for each significant motif.
	The lines are grouped by motif, and groups are separated by a line
	starting with the character "#".
        </p>
        <p>
	Each line in the file contains the following fields:
        </p>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'sequences-table':
      html = `
	<table border=1>
          <tr>
	    <td>motif_DB</td>
	    <td>motif_ID</td>
	    <td>seq_ID</td>
	    <td><i>label_score</i></td>
	    <td><i>class_score</i></td>
	    <td>class</td>
          </tr>
        </table>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'sequences-description':
      html = `
	  <ul>
            <li>motif_DB</td> <td>the name of the sequence file</li>
	    <li>motif_ID</td> <td>the ID of the motif</li> 
	    <li>seq_ID</td> <td>the ID of the sequence</li>
	    <li><i>label_score</i> (either FASTA_score or PWM_score)</td> <td>the value of the score used to label it as positive</li> 
	    <li><i>class_score</i> (either PWM_score or FASTA_score)</td> <td>the value of the score used to classify it as positive</li> 
	    <li>class - whether the sequence is a true positive, 'tp', or a false positive, 'fp'</li>
	  <ul>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
  }
}
