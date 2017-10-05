function print_ame_doc(id, doc_type) {
  var html;
  switch (doc_type) {
    case 'results-header':
      html = `
	<p>
          AME outputs a tab-separated values (TSV) file ('ame.tsv') that contains one line for each motif
	  found to be significantly enriched.
	  The lines are sorted in order of decreasing statistical significance.
          The first line contains the (tab-separated) names of the fields.
	  Your command line is given at the end of the file in a comment line starting with the
	  character '#'.
	</p>
	<p>
	  The <a href="http://meme-suite.org/doc/ame-output-format.html">AME Results TSV Format</a> 
	  differs depending on the choice of method for measuring motif enrichment,
	  as described below. 
	</p>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'results-table':
      html = `
	<table border=1>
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
	<p>For all methods, the first columns are:
	  <ul>
	    <li>rank - the rank of the significance of the motif in the sorted results
	    <li>motif_DB - the name of the file of motifs containing the motif
	    <li>motif_ID - the ID of the motif
	    <li>motif_alt_ID - the alternate ID of the motif
	    <li>consensus - a consensus sequence computed for the motif
                (as described <a href="#consensus_doc">below</a>).
	    <li>p-value - the significance of the motif enrichment according to the test
	    <li>adj_p-value - the significance, corrected for the number of tests performed
	    <li>E-value - the adjusted <i>p</i>-value multiplied times the number of motifs in the input file(s)
	    <li>tests - the number of tests performed; used in correcting the <i>p</i>-value
	  </ul>
	</p>
	<p>The following additional columns are present when the method is 
          <span class=popt>fisher</span>, 
          <span class=popt>ranksum</span>, 
          <span class=popt>3dmhg</span> or 
          <span class=popt>4dmhg</span>:
	  <ul>
	    <li>FASTA_LE - the optimal threshold for <b>labeling</b> sequences as positive; 
	    sequences with FASTA score less than or equal to the threshold are labeled as positive; 
            this field will be contain the number of primary sequences if you provided
	    a control file (using option <code>--control</code>); this field will contain the size of the 
	    partition if you specified one (using option <code>--fix-partition</code>)
	    <li>pos - number of sequences <b>labeled</b> as positive
	    <li>neg - number of sequences <b>labeled</b> as negative
	  </ul>
	</p>
	<p>The following additional columns are present when the method is <span class=popt>fisher</span>:
	  <ul>
	    <li>PWM_GE - the optimal threshold on PWM score for <b>classifying</b> sequences as positive;
		sequences with PWM score greater than or equal to the threshold are classified as positive
	    <li>TP - the number of true positive sequences: sequences both <b>labeled</b> and <b>classified</b> as positive
	    <li>%TP - the percentage of true positive sequences: percentage of sequences <b>labeled</b> positive and <b>classified</b> as positive
	    <li>FP - the number of false positive sequences: sequences <b>labeled</b> negative but <b>classified</b> as positive
	    <li>%TP - the percentage of false positive sequences: sequences <b>labeled</b> negative but <b>classified</b> as positive
	  </ul>
	</p>
	<p>The following additional columns are present when the method is <span class=popt>ranksum</span>:
	  <ul>
	    <li>U - the value of the Mann-Whitney <i>U</i> statistic
	    <li>pleft - the left-tailed <i>p</i>-value of the rank-sum test
	    <li>pright - the right-tailed <i>p</i>-value of the rank-sum test
	    <li>pboth - the two-tailed <i>p</i>-value of the rank-sum test
	    <li>adj_pleft - the left-tailed <i>p</i>-value of the rank-sum test, adjusted for multiple tests
	    <li>adj_pright - the right-tailed <i>p</i>-value of the rank-sum test, adjusted for multiple tests
	    <li>adj_both - the two-tailed <i>p</i>-value of the rank-sum test, adjusted for multiple tests
	  </ul>
	</p>
	<p>The following additional columns are present when the method is <span class=popt>pearson</span>:
	  <ul>
	    <li>Pearson_CC - the correlation coefficient of the PWM and FASTA scores of positive sequences
	    <li>mean_squared_error - the mean-squared error of the regression line between PWM and FASTA scores
	    <li>slope - the slope of the regression line
	    <li>intercept - the y-intercept of the regression line
	  </ul>
	</p>
	<p>The following additional column is present when the method is <span class=popt>spearman</span>:
	  <ul>
	    <li>Spearman_CC - the correlation coefficient of the PWM and FASTA ranks of positive sequences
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
            <li>motif_DB - the name of the sequence file</li>
	    <li>motif_ID - the ID of the motif</li> 
	    <li>seq_ID - the ID of the sequence</li>
	    <li><i>label_score</i> (either FASTA_score or PWM_score) - the value of the score used to label it as positive</li> 
	    <li><i>class_score</i> (either PWM_score or FASTA_score) - the value of the score used to classify it as positive</li> 
	    <li>class - whether the sequence is a true positive, 'tp', or a false positive, 'fp'</li>
	  <ul>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
  }
}
