import { getScores } from "@/lib/results";

export const dynamic = "force-dynamic";

export async function GET() {
  try {
    return Response.json({ scores: await getScores() });
  } catch (error) {
    console.error(error);
    return Response.json({ error: "results unavailable" }, { status: 500 });
  }
}
