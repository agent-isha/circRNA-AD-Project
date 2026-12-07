# Draft note to the GSE339279 submitters (not sent)

**To:** the GEO series contact listed on GSE339279 (Series_contact_email in the series matrix).
**Send it yourself** from your own account, if you want to; edit freely. Nothing has been sent.

---

**Subject:** GSE339279: possible offset between sample characteristics and libraries (total RNA-Seq)

Dear Dr. Knyshov,

Thank you for making GSE339279 public. While reanalysing it, I found what looks like an offset between the sample characteristics (sex, diagnosis, age, RQN, batch) and the libraries in the total RNA-Seq samples. I would be grateful if you could confirm or correct it.

**What I observed**
- Sex inferred from the data (XIST and chrY genes) agrees across your processed total-RNA, poly(A)+ and poly(A)− files, and with the raw reads in SRA (PRJNA1498080) for all 142 total RNA-Seq libraries.
- The recorded sex disagrees with all of these for 34 libraries: 1039, 1049, 1050, 1051, 1054, 1059, 1061, 1080, 1082, 1083, 1084, 1090, 1093, 1107, 1109, 1113, 1119, 1121, 1124, 1129, 1130, 1132, 1138, 1142, 1147, 1174, 1179, 1186, 1204, 1210, 1215, 1220, 1221, 1223.
- In library-number order, the recorded characteristics fit the data exactly if they are offset by one sample from about library 1039 and by two samples from library 1082 onward (library 1000 to ~1038 fit as published). The recorded RQN shows the same two break points independently.

**Questions**
1. Could the characteristics have been offset when the GEO metadata sheet was prepared?
2. If so, could you share (or update on GEO) the correct sex, diagnosis, age, RQN and batch for each library, particularly around libraries 1033–1044 and 1079–1085, where I cannot place the break exactly?

I'm happy to send the per-library table and code. Thank you for your time.

Best regards,
[your name, affiliation]
