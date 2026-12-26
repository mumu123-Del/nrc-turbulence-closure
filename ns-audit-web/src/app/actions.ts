"use server";

import { db } from "@/db";
import { claims, reviews } from "@/db/schema";
import { eq } from "drizzle-orm";
import { revalidatePath } from "next/cache";

export async function addReview(formData: FormData) {
  const claimId = Number(formData.get("claimId"));
  const reviewer = String(formData.get("reviewer") ?? "").trim().slice(0, 60);
  const note = String(formData.get("note") ?? "").trim().slice(0, 1000);
  if (!Number.isInteger(claimId) || !reviewer || !note) return;
  const [found] = await db.select({ id: claims.id }).from(claims).where(eq(claims.id, claimId));
  if (!found) return;
  await db.insert(reviews).values({ claimId, reviewer, note });
  revalidatePath("/");
}
