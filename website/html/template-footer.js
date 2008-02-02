/* 
 * $Id$
 * 
 * $Log$
 * Revision 1.2  2006/03/07 23:30:20  nadya
 * merge branches v3_5_1 and v3_5_2 back to the trunk
 *
 * Revision 1.1.2.1  2006/02/22 20:47:48  nadya
 * initial revision. enabling styling with js and css
 *
 */
/* 
   Note: all relative links require "html_path+" to work in both
   the html/ and cgi-bin/ directories.
   The global html_path is defined in template-css.js, or by the user
   prior to calling that script.
*/
document.write('\
    <table align="center">\
      <tr>\
        <td><a href="' + html_path + 'intro.html">Introduction</a></td>\
        <td><a href="' + html_path + 'general-faq.html">FAQ</a></td>\
        <td><a href="https://www.nbcr.net/forum/viewforum.php?f=5">Forum</a></td>\
        <td><a href="' + html_path + 'release_notes.html">Release Notes</a></td>\
        <td><a href="' + html_path + 'papers.html">Papers</a></td>\
        <td><a href="' + html_path + 'meme-download.html">Download</a></td>\
        <td><a href="' + html_path + 'COPYRIGHT.html">License</a></td>\
      </tr>\
    </table>\
');

document.write("</td>");
document.write("</tr>");
document.write("</table>");
document.write("</div>");
