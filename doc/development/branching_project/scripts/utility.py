#!/usr/bin/env python
# AUTHOR: Tom Whitington, adapted from Emma Redhead & Timothy Bailey
# CREATE DATE: 9 MAY 2006

import fileinput, sys, string

class FormatError(Exception):
    def __init__(self, msg):
        self.args = msg
    def __str___(self):
        return repr(self.args)

